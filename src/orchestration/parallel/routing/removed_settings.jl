# Settings that used to steer parallelism and are gone. Parallel is the default
# and the policy chooses serial or parallel for each run, so a script that still
# sets one of these would believe it had pinned a route that nothing pins any
# more. Each is named once per process and then ignored; a caller is never
# stopped. Remove this file a release after the warnings have been seen.

const _REMOVED_ENV_VARS = [
    # Profile and policy switches (the policy is always on).
    "SPACEAGORA_PARALLEL_PROFILE",
    "SPACEAGORA_PARALLEL_POLICY_ADAPTIVE",
    "SPACEAGORA_PARALLEL_POLICY_V2",
    "SPACEAGORA_PARALLEL_POLICY_INNER_SCHEDULER",
    "SPACEAGORA_PARALLEL_MIXED_DISPATCH",
    "SPACEAGORA_OUTER_PARALLEL_ACTIVE",
    "SPACEAGORA_PERF_PARALLEL_BACKEND",
    "SPACEAGORA_PERF_OUTER_ROUTE_ADAPTIVE",
    # Per-surface thread modes (the policy decides; tests and benchmarks force a plan).
    "SPACEAGORA_DENSITY_CALLBACK_PARALLEL",
    "SPACEAGORA_CONTROL_CALLBACK_PARALLEL",
    "SPACEAGORA_THERMAL_CALLBACK_PARALLEL",
    "SPACEAGORA_MULTIBODY_PARALLEL",
    "SPACEAGORA_EFFECTOR_PARALLEL",
    "SPACEAGORA_RHS_BATCH_PARALLEL",
    "SPACEAGORA_RHS_EXECUTION_MODE",
    # Predictive campaign planner, machine constants and corrections.
    "SPACEAGORA_PREDICTIVE_FORCE_PLAN",
    "SPACEAGORA_PREDICTIVE_MARGIN",
    "SPACEAGORA_PREDICTIVE_GUARD_FACTOR",
    "SPACEAGORA_PREDICTIVE_GUARD_ROUTE_SWITCH",
    "SPACEAGORA_PREDICTIVE_HEAP_MODEL",
    "SPACEAGORA_PREDICTIVE_INNER_CURVE",
    "SPACEAGORA_PREDICTIVE_LOCAL_SLOTS_MAX",
    "SPACEAGORA_PREDICTIVE_LOCAL_THRASH",
    "SPACEAGORA_PREDICTIVE_REMOTE_OVERHEAD",
    "SPACEAGORA_PLANNER_ALLOW_MIXED",
    "SPACEAGORA_CAMPAIGN_PLANNER",
    "SPACEAGORA_CAMPAIGN_CORRECTIONS",
    "SPACEAGORA_CAMPAIGN_CORRECTIONS_PATH",
    "SPACEAGORA_CAMPAIGN_CORRECTION_STEP",
    "SPACEAGORA_CAMPAIGN_CORRECTION_PRIOR_SHARE",
    "SPACEAGORA_CAMPAIGN_CORRECTION_STALE_CAMPAIGNS",
    "SPACEAGORA_COST_CONSTANTS_PATH",
    "SPACEAGORA_INNER_CURVE_SUPERLINEAR_SLACK",
    # Outer-route bandit and its stored state.
    "SPACEAGORA_OUTER_ROUTE_PROVEN_ALL",
    "SPACEAGORA_OUTER_ROUTE_STATE_PATH",
    "SPACEAGORA_PERF_OUTER_ROUTE_FAILURE_PENALTY_S",
    "SPACEAGORA_PERF_OUTER_ROUTE_MIN_SAMPLES",
    "SPACEAGORA_PERF_OUTER_ROUTE_STATE_PATH",
    "SPACEAGORA_PERF_OUTER_ROUTE_STATE_PERSIST",
    "SPACEAGORA_PERF_OUTER_ROUTE_STATE_RESET",
    # Persistent hints, measured reward and the regret guard.
    "SPACEAGORA_PARALLEL_POLICY_PERSISTENT_HINTS",
    "SPACEAGORA_PARALLEL_POLICY_MEASURED_REWARD",
    "SPACEAGORA_PARALLEL_POLICY_STATE_PATH",
    "SPACEAGORA_PARALLEL_POLICY_STATE_PERSIST",
    "SPACEAGORA_PARALLEL_POLICY_STATE_RESET",
    "SPACEAGORA_PARALLEL_POLICY_HINT_EXPLORATION",
    "SPACEAGORA_PARALLEL_POLICY_HINT_MIN_SAMPLES",
    "SPACEAGORA_PARALLEL_POLICY_HINT_WORK_RATIO",
    "SPACEAGORA_PARALLEL_POLICY_WINDOW",
    "SPACEAGORA_PARALLEL_POLICY_CONTROL_TAIL_GUARD",
    "SPACEAGORA_POLICY_REGRET_GUARD",
    "SPACEAGORA_POLICY_REGRET_MARGIN",
    "SPACEAGORA_POLICY_REGRET_MIN_SOLVES",
    # Fixed thread-count floors (measured work and the region trials decide widths).
    "SPACEAGORA_AUTO_THREAD_MIN_BUDGET",
    "SPACEAGORA_DENSITY_CALLBACK_AUTO_THREAD_MIN_BUDGET",
    "SPACEAGORA_DENSITY_CALLBACK_LOCKFREE_AUTO_THREAD_MIN_BUDGET",
    "SPACEAGORA_THERMAL_CALLBACK_AUTO_THREAD_MIN_BUDGET",
    "SPACEAGORA_EFFECTOR_FLAT_MIN_THREAD_BUDGET",
    # The pre-solve density callback width sweep.
    "SPACEAGORA_CALLBACK_WIDTH_CALIBRATE",
    "SPACEAGORA_CALLBACK_WIDTH_CALIBRATE_N_TIMED",
    "SPACEAGORA_CALLBACK_WIDTH_CALIBRATE_MIN_STEPS",
    # GRAM pool thresholds (the route trial decides).
    "SPACEAGORA_GRAM_ISOLATED_POOL_THRESHOLD",
    "SPACEAGORA_GRAM_ISOLATED_POOL_MAX_WORKERS",
    "SPACEAGORA_GRAM_PROCESS_POOL_THRESHOLD",
    # RHS calibration knobs (the confidence-interval rule decides).
    "SPACEAGORA_RHS_CALIBRATE_SEED_TOPK",
    "SPACEAGORA_RHS_CALIBRATE_SEED_DISAGREE_MARGIN",
    "SPACEAGORA_RHS_CALIBRATE_SEED_ACCEPT_WINNER",
    "SPACEAGORA_RHS_CALIBRATE_TIE_MARGIN",
    "SPACEAGORA_RHS_CALIBRATE_INTERLEAVE",
    "SPACEAGORA_RHS_CALIBRATE_SCORE",
    "SPACEAGORA_RHS_CALIBRATE_SKIP_RATIO",
    "SPACEAGORA_RHS_CALIBRATE_PIN_MARGIN",
    "SPACEAGORA_RHS_CALIBRATE_HEURISTIC_VOTES",
    "SPACEAGORA_RHS_CALIBRATE_CACHE_HEURISTIC",
    "SPACEAGORA_RHS_LOCK_WIDTH_CAP",
    "SPACEAGORA_RHS_LOCK_CAP_FLOOR_RHO",
    "SPACEAGORA_RHS_CALIBRATE_OVERRIDE_MARGIN",
    "SPACEAGORA_RHS_CALIBRATE_CONFIRM",
    "SPACEAGORA_RHS_CALIBRATE_CONFIRM_SOLVES",
    "SPACEAGORA_RHS_CALIBRATE_CONFIRM_MARGIN",
    "SPACEAGORA_RHS_CALIBRATE_SWEEP_NS_FLOOR",
    "SPACEAGORA_RHS_CALIBRATE_REVERIFY_SHARE",
    "SPACEAGORA_RHS_CALIBRATE_MIN_SOLVE_S",
    # The per-region width search (it lost to the static routes).
    "SPACEAGORA_RHS_REGION_WIDTH",
    "SPACEAGORA_RHS_REGION_WIDTH_TRACE",
]

const _REMOVED_ENV_LOCK = ReentrantLock()
const _REMOVED_WARNED = Set{String}()

# Each name warns once per process however many runs follow.
function _first_time(name::AbstractString)::Bool
    lock(_REMOVED_ENV_LOCK) do
        name in _REMOVED_WARNED && return false
        push!(_REMOVED_WARNED, name)
        return true
    end
end

"""
    warn_removed_env_once()

Warn, once per process and name, about every removed parallelism variable that
is set in the environment. The variables are ignored. Cheap enough to call on
every run: it is a lookup per name.
"""
function warn_removed_env_once()::Nothing
    fresh = String[n for n in _REMOVED_ENV_VARS if haskey(ENV, n) && _first_time(n)]
    isempty(fresh) && return nothing
    @warn "Ignoring removed parallelism environment variables: " * join(fresh, ", ") *
          ". Parallel execution is the default and the policy chooses serial or parallel " *
          "per run; only SPACEAGORA_CORE_BUDGET and SPACEAGORA_MEMORY_BUDGET_GB limit it."
    return nothing
end

"""
    warn_removed_setting_once(name, replacement)

Warn once per process that the keyword `name` is ignored, and say what to do
instead. `name` identifies the keyword together with its caller, such as
`"run_monte_carlo(threads=)"`.
"""
function warn_removed_setting_once(name::AbstractString, replacement::AbstractString)::Nothing
    _first_time(name) || return nothing
    @warn "$(name) is ignored: $(replacement)"
    return nothing
end

# For tests of the warnings themselves.
_reset_removed_warnings!() = lock(() -> empty!(_REMOVED_WARNED), _REMOVED_ENV_LOCK)
