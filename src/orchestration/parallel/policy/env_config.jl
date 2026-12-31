@inline function parse_bool_env(name::String, default::Bool)::Bool
    raw = lowercase(strip(get(ENV, name, default ? "1" : "0")))
    if raw in ("1", "true", "yes", "on")
        return true
    elseif raw in ("0", "false", "no", "off")
        return false
    end
    throw(ArgumentError("Invalid $name='$raw'. Use one of: 1/0, true/false, yes/no, on/off."))
end

@inline function parse_parallel_mode_env(name::String; default::String="auto")::Symbol
    mode = lowercase(strip(get(ENV, name, default)))
    if mode in ("off", "none", "serial", "0", "false", "no")
        return :off
    elseif mode in ("on", "thread", "threads", "1", "true", "yes")
        return :on
    elseif mode == "auto"
        return :auto
    end
    throw(ArgumentError("Unsupported $name='$mode'. Use one of: off, auto, on."))
end

@inline function parse_thread_threshold_env(name::String, default::Int)::Int
    raw = strip(get(ENV, name, string(default)))
    threshold = try
        parse(Int, raw)
    catch
        throw(ArgumentError("$name must be an integer, got '$raw'"))
    end
    return max(1, threshold)
end

@inline function parse_float_env(name::String, default::Float64)::Float64
    raw = strip(get(ENV, name, string(default)))
    value = try
        parse(Float64, raw)
    catch
        throw(ArgumentError("$name must be a float, got '$raw'"))
    end
    return value
end

@inline function parse_nonnegative_int_env(name::String, default::Int)::Int
    raw = strip(get(ENV, name, string(default)))
    value = try
        parse(Int, raw)
    catch
        throw(ArgumentError("$name must be an integer, got '$raw'"))
    end
    return max(0, value)
end

@inline inner_scheduler_mode()::Symbol = something(forced_plan().scheduler, :static)

@inline function inner_dynamic_chunk_size()::Int
    return parse_thread_threshold_env("SPACEAGORA_PARALLEL_POLICY_INNER_DYNAMIC_CHUNK", 1)
end

@inline function _safe_token(raw)::String
    token = lowercase(strip(String(raw)))
    token = replace(token, r"[^a-z0-9._-]+" => "_")
    return isempty(token) ? "default" : token
end

# Whether this run is one sample of a campaign's split (a thread split's scoped
# value, or a pool worker); a forced plan can declare it for a run no campaign
# wraps.
@inline outer_parallel_active()::Bool = ParallelProfiles.inside_outer_split()

@inline function _default_thread_pool_size()::Int
    return Threads.nthreads()
end

# Engine and callback code reaches the forced plan through this module, which
# both already depend on.
@inline forced_plan() = ParallelProfiles.forced_plan()

# The thread mode of one inner-parallelism surface (a field of the forced plan):
# the policy's `:auto` unless a test or benchmark forces it.
@inline function policy_mode(surface::Symbol)::Symbol
    forced = getfield(forced_plan(), surface)
    return forced === nothing ? :auto : forced
end

# A fixed choice, not a measured or hardware safety limit: it is the value the
# policy's old minimum thread budget had by default (below it the policy turned
# inner threading off). PR 668 capped the inner width at the physical cores
# (4b22405d3), first letting it drop under this value; GitHub runners report 2
# physical cores at -t 4, so suites 02 and 04 saw threading off where they
# expect it on, and 8ced6dd86 kept the cap at or above it (df30e4014 later
# added the one-socket cap with the same floor). Its 64-core
# measurements cover the cap itself, not the number 4. Kept so 2-core runners
# and laptops behave as they did; the test that fakes a 2-core topology checks it.
const _INNER_BUDGET_CAP_FLOOR = 4

# The budget the solve is running at: what the rules give, or the narrower
# budget the run's solve-width trial has set (`solve_width_budget`, 0 = unset).
# Only the solver's own task sees the run's context; other tasks read the rules.
@inline function effective_inner_thread_budget()::Int
    budget = _rules_inner_thread_budget()
    knob = _active_policy_context().solve_width_budget
    return knob > 0 ? min(budget, knob) : budget
end

@inline function _rules_inner_thread_budget()::Int
    forced = forced_plan().rhs_width
    split = ParallelProfiles.outer_split()
    raw = if forced !== nothing
        string(forced)
    elseif split !== nothing && split.inner_thread_budget !== nothing
        string(split.inner_thread_budget)
    else
        strip(get(ENV, "SPACEAGORA_INNER_THREAD_BUDGET", "0"))
    end
    budget = try
        parse(Int, raw)
    catch
        throw(ArgumentError("SPACEAGORA_INNER_THREAD_BUDGET must be an integer, got '$raw'"))
    end
    # Never wider than the physical cores: SMT siblings share a core, so a wider
    # region runs its siblings at half speed and the barrier waits for the
    # slower one. Measured at -t 128 on 64 cores (4096 spacecraft): 3.2-4.0 s
    # uncapped against 1.4 s capped at 64 on the gravity row. The bound never
    # drops below _INNER_BUDGET_CAP_FLOOR.
    physical = ParallelProfiles.machine_topology().physical_cores
    available = _default_thread_pool_size()
    physical > 0 && (available = min(available, max(physical, _INNER_BUDGET_CAP_FLOOR)))
    if budget <= 0
        # An automatic width also stays on one socket: on a 2 x 64-core node a
        # 128-wide region was no faster per RHS call than a 64-wide one, and the
        # whole solve was slower and less predictable (measurements and what is
        # known of the cause in docs/contributing/parallel_internals.md).
        # Campaigns still use the second socket through the outer process split;
        # an explicit budget is the caller's call and keeps the node cap.
        if forced === nothing && (split === nothing || split.inner_thread_budget === nothing)
            socket = ParallelProfiles.machine_topology().physical_cores_per_socket
            socket > 0 && (available = min(available, max(socket, _INNER_BUDGET_CAP_FLOOR)))
        end
        return max(1, available)
    end
    return max(1, min(available, budget))
end

@inline function _telemetry_bucket(source::Symbol)::Symbol
    if source == :density_callback
        return :density
    elseif source == :control_callback
        return :control
    elseif source == :multibody
        return :multibody
    end
    return :other
end

"""
    snapshot_policy_decision_env(; adaptive_override = nothing) -> PolicyDecisionEnvConfig

Resolve the env-derived knobs consulted on every `thread_policy_decision` call
and every `record_policy_observation!` call into a typed snapshot.  Built once
at run_simulation setup so hot paths avoid process-global ENV access; values
reflect ENV (and any active engine overrides) at snapshot time.

`adaptive_override` forces `adaptive_enabled` regardless of the environment, so
a caller that has decided this workload has nothing to adapt can say so without
mutating process-global ENV. ENV would be the obvious route and is the wrong
one: a threaded outer campaign runs several solves concurrently in one process,
and `withenv` around a solve would leak the setting into its siblings.
"""
function snapshot_policy_decision_env(;
    adaptive_override::Union{Nothing, Bool} = nothing
)::PolicyDecisionEnvConfig
    return PolicyDecisionEnvConfig(
        effective_inner_thread_budget(),
        outer_parallel_active(),
        adaptive_override === nothing ? adaptive_policy_enabled() : adaptive_override,
        policy_v2_enabled(),
    )
end

# The adaptive width bookkeeping and the revised (V2) routing are the policy;
# only a forced baseline switches them off.
@inline adaptive_policy_enabled()::Bool = something(forced_plan().adaptive, true)
@inline policy_v2_enabled()::Bool = something(forced_plan().adaptive, true)
