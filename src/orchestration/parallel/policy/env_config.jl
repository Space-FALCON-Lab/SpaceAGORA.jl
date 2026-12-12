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

@inline function inner_scheduler_mode()::Symbol
    flag_policy_active() && return :static
    mode = lowercase(strip(get(ENV, "SPACEAGORA_PARALLEL_POLICY_INNER_SCHEDULER", "static")))
    if mode in ("static", "strided")
        return :static
    elseif mode == "dynamic"
        return :dynamic
    end
    throw(ArgumentError("Unsupported SPACEAGORA_PARALLEL_POLICY_INNER_SCHEDULER='$mode'. Use one of: static, dynamic."))
end

@inline function inner_dynamic_chunk_size()::Int
    return parse_thread_threshold_env("SPACEAGORA_PARALLEL_POLICY_INNER_DYNAMIC_CHUNK", 1)
end

@inline function _safe_token(raw)::String
    token = lowercase(strip(String(raw)))
    token = replace(token, r"[^a-z0-9._-]+" => "_")
    return isempty(token) ? "default" : token
end

# A campaign's split is scoped to its samples; the variable is the harness's and
# a user's way of saying the same for a run no campaign wraps.
@inline outer_parallel_active()::Bool =
    ParallelProfiles.outer_split() !== nothing ||
    (!flag_policy_active() && parse_bool_env("SPACEAGORA_OUTER_PARALLEL_ACTIVE", false))

@inline function _default_thread_pool_size()::Int
    try
        return Threads.nthreads()
    catch
        return Threads.nthreads()
    end
end

# Engine and callback code reaches the forced plan through this module, which
# both already depend on.
@inline forced_plan() = ParallelProfiles.forced_plan()
@inline flag_policy_active() = ParallelProfiles.flag_policy_active()

# The mode of one inner-parallelism surface. Under `SolverConfig(parallel=true)`
# every surface is on auto whatever the shell exported; otherwise the variable.
@inline function policy_mode_env(name::String; default::String="auto")::Symbol
    flag_policy_active() && return :auto
    return parse_parallel_mode_env(name; default=default)
end

@inline function effective_inner_thread_budget()::Int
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
    available = _default_thread_pool_size()
    if budget <= 0
        return max(1, available)
    end
    return max(1, min(available, budget))
end

@inline function auto_thread_min_budget()::Int
    return parse_thread_threshold_env("SPACEAGORA_AUTO_THREAD_MIN_BUDGET", 4)
end

@inline function auto_thread_min_budget(source::Symbol)::Int
    default_budget = auto_thread_min_budget()
    if source == :density_callback
        return parse_thread_threshold_env(
            "SPACEAGORA_DENSITY_CALLBACK_AUTO_THREAD_MIN_BUDGET",
            max(default_budget, 16),
        )
    elseif source == :density_callback_lockfree
        # A lock-free density model (e.g. GRAMAtmosphereModelSurrogate) has no
        # global-lock oversubscription cost to guard against -- the 16-thread
        # floor above exists for native/locked GRAM specifically, and gates
        # the lock-free surrogate for no reason. Falls through to the general
        # default (4) like :multibody/:dynamic_effectors/:control_callback.
        return parse_thread_threshold_env(
            "SPACEAGORA_DENSITY_CALLBACK_LOCKFREE_AUTO_THREAD_MIN_BUDGET",
            default_budget,
        )
    elseif source == :thermal_callback
        return parse_thread_threshold_env(
            "SPACEAGORA_THERMAL_CALLBACK_AUTO_THREAD_MIN_BUDGET",
            max(default_budget, 16),
        )
    end
    return default_budget
end

@inline function _telemetry_bucket(source::Symbol)::Symbol
    if source == :density_callback || source == :density_callback_lockfree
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
        auto_thread_min_budget(),
        auto_thread_min_budget(:density_callback),
        auto_thread_min_budget(:density_callback_lockfree),
        auto_thread_min_budget(:thermal_callback),
        adaptive_override === nothing ? adaptive_policy_enabled() : adaptive_override,
        policy_v2_enabled(),
    )
end

@inline function _snapshot_auto_min_budget(env::PolicyDecisionEnvConfig, source::Symbol)::Int
    if source == :density_callback
        return env.auto_min_budget_density
    elseif source == :density_callback_lockfree
        return env.auto_min_budget_density_lockfree
    elseif source == :thermal_callback
        return env.auto_min_budget_thermal
    end
    return env.auto_min_budget_default
end

@inline adaptive_policy_enabled()::Bool =
    flag_policy_active() || parse_bool_env("SPACEAGORA_PARALLEL_POLICY_ADAPTIVE", false)

# SPACEAGORA_PARALLEL_POLICY_V2: the switch for the revised policy behaviours,
# on under `SolverConfig(parallel=true)`. Without it the nested-inner
# gate (`_nested_inner_split_pays`), the core-budget Monte Carlo default, the
# memory-aware process pool and the callback width sweep keep their shipped
# behaviour.
@inline policy_v2_enabled()::Bool =
    flag_policy_active() || parse_bool_env("SPACEAGORA_PARALLEL_POLICY_V2", false)
