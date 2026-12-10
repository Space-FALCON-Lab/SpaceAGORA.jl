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

@inline persistent_hints_enabled()::Bool = parse_bool_env("SPACEAGORA_PARALLEL_POLICY_PERSISTENT_HINTS", false)

# How much work a decision must guard before the persistent-hint layer is worth
# consulting, expressed as a multiple of what one consultation costs.
#
# Both sides of that comparison are MEASURED, so nothing here is tuned to one
# machine. The cost side is probed at first use by
# `hint_overhead_ns()` (240 ns on this repo's reference box, something else
# elsewhere); the work side is `AdaptiveControllerState.elapsed_ema_ns`, the
# moving average of the region each decision for that source actually guards.
# Only the ratio between them is a constant, and a ratio is dimensionless: at
# the default the layer is consulted whenever a consultation would cost under
# one percent of the work it is deciding about, on any machine.
#
# This replaced a hard-coded "off whenever an outer split is active", which was
# the right call on the workloads it was measured on and the wrong KIND of rule:
# it baked a threshold discovered on a 12-core box into a boolean. The
# distinction it was really reaching for is that Monte Carlo samples guard very
# little work per decision while constellation solves guard a great deal, and
# that is exactly what this measures directly.
#
# Zero disables the gate and always consults the layer, which is the behaviour
# before any of this and what the isolating A/B reverts to on its B side.
@inline function hint_work_ratio()::Float64
    raw = strip(get(ENV, "SPACEAGORA_PARALLEL_POLICY_HINT_WORK_RATIO", "100"))
    v = try
        parse(Float64, raw)
    catch
        throw(ArgumentError("SPACEAGORA_PARALLEL_POLICY_HINT_WORK_RATIO must be a float, got '$raw'"))
    end
    return max(0.0, v)
end

@inline function persistent_hints_persist_enabled()::Bool
    return parse_bool_env("SPACEAGORA_PARALLEL_POLICY_STATE_PERSIST", persistent_hints_enabled())
end

@inline function persistent_hints_state_reset_requested()::Bool
    return parse_bool_env("SPACEAGORA_PARALLEL_POLICY_STATE_RESET", false)
end

@inline function persistent_hints_exploration()::Float64
    c = parse_float_env("SPACEAGORA_PARALLEL_POLICY_HINT_EXPLORATION", 1.5)
    return c > 0.0 ? c : 1.5
end

@inline function persistent_hints_min_samples()::Int
    return parse_thread_threshold_env("SPACEAGORA_PARALLEL_POLICY_HINT_MIN_SAMPLES", 2)
end

@inline function _persistent_hint_default_path()::String
    profile = _safe_token(get(ENV, "SPACEAGORA_PARALLEL_PROFILE", "default"))
    machine = _safe_token(get(ENV, "SPACEAGORA_PERF_MACHINE_LABEL", "default"))
    threads = Threads.nthreads()
    return joinpath(
        pwd(),
        "output",
        "parallel_policy_state",
        "inner_policy_state_$(profile)_$(machine)_t$(threads).toml"
    )
end

# The absolute, normalized path an `*_PATH` override variable names (relative
# to the working directory), or `nothing` when it is unset or empty. Shared by
# the modules that load after this one.
@inline function _env_path_override(name::AbstractString)::Union{Nothing, String}
    override = strip(get(ENV, name, ""))
    isempty(override) && return nothing
    return normpath(isabspath(override) ? override : joinpath(pwd(), override))
end

@inline function _persistent_hint_path()::String
    override = _env_path_override("SPACEAGORA_PARALLEL_POLICY_STATE_PATH")
    return override === nothing ? normpath(_persistent_hint_default_path()) : override
end

@inline outer_parallel_active()::Bool = parse_bool_env("SPACEAGORA_OUTER_PARALLEL_ACTIVE", false)

@inline function _default_thread_pool_size()::Int
    try
        return Threads.nthreads()
    catch
        return Threads.nthreads()
    end
end

@inline function effective_inner_thread_budget()::Int
    raw = strip(get(ENV, "SPACEAGORA_INNER_THREAD_BUDGET", "0"))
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
        persistent_hints_enabled(),
        adaptive_measured_reward_enabled(),
        hint_work_ratio(),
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

@inline adaptive_policy_enabled()::Bool = parse_bool_env("SPACEAGORA_PARALLEL_POLICY_ADAPTIVE", false)

# SPACEAGORA_PARALLEL_POLICY_V2: the one switch for the revised policy
# behaviours. OFF reproduces the shipped algorithm bit for bit, so a paired
# probe with this as its only difference attributes cleanly. Profile R6 sets it;
# nothing else does.
#
# What it currently changes, each a defect found by reading the shipped code:
#   - `_hint_layer_pays` fails CLOSED on a source with no work estimate yet,
#     instead of consulting the hint store on every call forever.
#   - The hint layer's confidence width is scaled by the arm's measured
#     standard deviation, as the outer-route selector's already is; unscaled it
#     was a few nanoseconds against means in microseconds, so the "UCB" chooser
#     was a greedy argmin after two samples.
#   - `record_policy_observation!` is handed the run's scoped context by callers
#     that have the params, so observations made on worker tasks reach the
#     context their decisions live in (see `policy_context_hint`).
#   - The outer-route selectors stop forced exploration once ANY candidate is
#     proven best, not only when the default is (`explore_until_any_proven`).
@inline policy_v2_enabled()::Bool = parse_bool_env("SPACEAGORA_PARALLEL_POLICY_V2", false)
# The AIMD controller (window / delta / rho / trim-quanta / bootstrap / tail
# guard) was removed on 2026-09-03. Its window score was a fill ratio that
# never read elapsed time, and since the width seed at the cap it had been a
# fixed point at full width; no measured case showed it winning. Without
# measured reward the width is the static min(items, budget).
@inline adaptive_measured_reward_enabled()::Bool = parse_bool_env("SPACEAGORA_PARALLEL_POLICY_MEASURED_REWARD", persistent_hints_enabled())
