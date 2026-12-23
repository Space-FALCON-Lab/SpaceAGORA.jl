@inline function _gram_track_cache_ignore_time_window()::Bool
    return ParallelPolicy.parse_bool_env("SPACEAGORA_GRAM_TRACK_CACHE_IGNORE_TIME_WINDOW", true)
end

@inline function _gram_track_cache_target_use_j2()::Bool
    return ParallelPolicy.parse_bool_env("SPACEAGORA_GRAM_TRACK_CACHE_TARGET_USE_J2", true)
end

# See CallbackEnvConfig.density_freeze_per_step docstring for the rationale.
#
# Native point GRAM is frozen by default; every other model keeps per-stage
# sampling. A native query costs 15-170 us and the explicit solver evaluates
# the RHS about seven times per step, so per-stage sampling made GRAM most of
# the run; freezing cut native calls 6.0x on the full Odyssey MarsGRAM
# reconstruction with apsis RMSE moving by 0.04 km or less, and moved LEO
# constellation positions by at most 4 cm after 1200 s (record of 2026-12-10).
# For Venus-GRAM, whose mean density depends on query history
# (`density_model_mean_history_dependent`), per-stage queries would also make
# the right-hand side depend on the order they were issued in. An explicit
# `off` opts out. `auto` freezes only history-dependent models (native GRAM
# with perturbed winds, or a history-dependent mean), while `on` freezes every
# model. Frozen, ordered samples avoid thread-scheduling dependence in the
# dynamics' native queries, but their accuracy must be checked against the
# application's requirements.
@inline function _density_freeze_per_step_mode()::Symbol
    raw = lowercase(strip(get(ENV, "SPACEAGORA_DENSITY_FREEZE_PER_STEP", "")))
    isempty(raw) && return :model_default
    raw == "auto" && return :auto
    return ParallelPolicy.parse_bool_env("SPACEAGORA_DENSITY_FREEZE_PER_STEP", false) ? :on : :off
end

@inline function _density_freeze_per_step_enabled(history_dependent::Bool, mean_history_dependent::Bool=false,
                                                  native_gram::Bool=false)::Bool
    mode = _density_freeze_per_step_mode()
    return mode === :on || (mode === :auto && history_dependent) ||
           (mode === :model_default && (mean_history_dependent || native_gram))
end

"""
    _run_density_history_dependent(args) -> Bool

Whether this run's native density queries carry query-history state that feeds
the dynamics: a history-dependent density model
(`EnvironmentModels.density_model_history_dependent`) with winds enabled. Per-
satellite GRAM instances are deep copies of the configured model, so the
configured model decides for them too.
"""
@inline function _run_density_history_dependent(args)::Bool
    env = args.environment_model
    _run_density_mean_history_dependent(args) && return true
    env.wind || return false
    return EnvironmentModels.density_model_history_dependent(env.density_model)
end

"""
    _run_density_mean_history_dependent(args) -> Bool

Whether the run's density model has a history-dependent mean
(`EnvironmentModels.density_model_mean_history_dependent`). Winds do not matter:
the mean density itself depends on the previous query.
"""
@inline _run_density_mean_history_dependent(args)::Bool =
    EnvironmentModels.density_model_mean_history_dependent(args.environment_model.density_model)

# Whether the run queries native point GRAM (per-satellite instances are copies
# of the configured model). Grid surrogates answer from their grid and are not.
@inline _run_density_native_gram(args)::Bool =
    args.environment_model.density_model isa EnvironmentModels.GRAMAtmosphereModel

@inline function _gram_entry_target_mode()::Symbol
    mode = lowercase(strip(get(ENV, "SPACEAGORA_GRAM_ENTRY_TARGET_MODE", "allen_eggers")))
    if mode in ("off", "none", "0", "false", "no")
        return :off
    elseif mode in ("allen_eggers", "allen-eggers", "allen", "ae", "on", "1", "true", "yes", "auto")
        return :allen_eggers
    end
    throw(ArgumentError("Unsupported SPACEAGORA_GRAM_ENTRY_TARGET_MODE='$mode'. Use one of: off, allen_eggers."))
end

@inline _gram_entry_target_cd() = max(0.05, _parse_float_env("SPACEAGORA_GRAM_ENTRY_TARGET_CD", 1.5))
@inline _gram_entry_target_dt() = max(0.05, _parse_float_env("SPACEAGORA_GRAM_ENTRY_TARGET_DT_S", 0.5))
@inline function _gram_entry_target_max_steps()::Int
    raw = strip(get(ENV, "SPACEAGORA_GRAM_ENTRY_TARGET_MAX_STEPS", "400"))
    parsed = try
        parse(Int, raw)
    catch
        throw(ArgumentError("SPACEAGORA_GRAM_ENTRY_TARGET_MAX_STEPS must be an integer value, got '$raw'"))
    end
    return max(8, parsed)
end

@inline function _density_callback_parallel_mode()::Symbol
    return ParallelPolicy.policy_mode(:density)
end

@inline function _density_callback_thread_threshold()::Int
    return ParallelPolicy.parse_thread_threshold_env("SPACEAGORA_DENSITY_CALLBACK_THREAD_THRESHOLD", 8)
end

@inline function _density_callback_allow_with_outer()::Bool
    return ParallelPolicy.parse_bool_env("SPACEAGORA_DENSITY_CALLBACK_PARALLEL_ALLOW_WITH_OUTER", false)
end

@inline function _density_batch_mode()::Symbol
    return ParallelPolicy.parse_parallel_mode_env("SPACEAGORA_DENSITY_BATCH_PARALLEL")
end

@inline function _density_batch_threshold()::Int
    return ParallelPolicy.parse_thread_threshold_env("SPACEAGORA_DENSITY_BATCH_THRESHOLD", 2)
end

"""
    _gram_isolated_pool_mode() -> Symbol

Whether the density callback's batch route spreads native GRAM across per-worker
instances instead of evaluating it serially behind the process-wide lock.

Default `auto`, which times whole steps on the pool against the locked route in the run and
keeps the faster (`ParallelPolicy.TimedChoice`), except when requested winds
depend on instance query history. The batch evaluator then retains the locked
route. The pinned wrapper's default
wind mode is perturbed; nominal winds must be selected explicitly for wind
queries to use the automatic pool. Calls with `wind=false` remain eligible.

Explicit `on` permits independent stochastic histories; its wind results can
depend on pool width and thread count. Nominal-wind identity checks do not
establish identity under perturbed winds. See
`docs/architecture/gram_thread_scaling.md` for the current mode constraints and
the private archive reference for the historical measurements.
"""
@inline function _gram_isolated_pool_mode()::Symbol
    route = ParallelPolicy.forced_plan().gram_route
    route === nothing || return route === :pool ? :on : :off
    return ParallelPolicy.parse_parallel_mode_env("SPACEAGORA_GRAM_ISOLATED_POOL"; default="auto")
end

# Fewer than two native items leave nothing to spread across instances.
const _GRAM_ISOLATED_POOL_MIN_ITEMS = 2

@inline function _gram_isolated_pool_enabled(num_items::Int)::Bool
    mode = _gram_isolated_pool_mode()
    if mode == :off
        return false
    elseif mode == :on
        return num_items > 0
    end
    return Threads.nthreads() > 1 && num_items >= _GRAM_ISOLATED_POOL_MIN_ITEMS
end

@inline function _control_callback_parallel_mode()::Symbol
    return ParallelPolicy.policy_mode(:control)
end

@inline function _control_callback_thread_threshold()::Int
    return ParallelPolicy.parse_thread_threshold_env("SPACEAGORA_CONTROL_CALLBACK_THREAD_THRESHOLD", 8)
end

@inline function _control_callback_allow_with_outer()::Bool
    return ParallelPolicy.parse_bool_env("SPACEAGORA_CONTROL_CALLBACK_PARALLEL_ALLOW_WITH_OUTER", false)
end

@inline function _thermal_callback_parallel_mode()::Symbol
    ParallelPolicy.forced_plan().thermal === nothing && return _density_callback_parallel_mode()
    return ParallelPolicy.policy_mode(:thermal)
end

@inline function _thermal_callback_thread_threshold()::Int
    if haskey(ENV, "SPACEAGORA_THERMAL_CALLBACK_THREAD_THRESHOLD")
        return ParallelPolicy.parse_thread_threshold_env("SPACEAGORA_THERMAL_CALLBACK_THREAD_THRESHOLD", 8)
    end
    return _density_callback_thread_threshold()
end

@inline function _thermal_callback_allow_with_outer()::Bool
    if haskey(ENV, "SPACEAGORA_THERMAL_CALLBACK_PARALLEL_ALLOW_WITH_OUTER")
        return ParallelPolicy.parse_bool_env("SPACEAGORA_THERMAL_CALLBACK_PARALLEL_ALLOW_WITH_OUTER", false)
    end
    return _density_callback_allow_with_outer()
end

@inline function _callback_outer_parallel_hint()::Bool
    return ParallelPolicy.outer_parallel_active()
end

# Per-satellite cost class for the density callback's thread decision.
#
# `thread_policy_decision` already carries a light-work guard -- `heavy_only`
# with `heavy_work` false pins `use_threads` to false -- and the effector policy
# has used it from the start, for exactly this reason: a dispatch that costs
# more than the work it hands out makes the callback slower, not faster. The
# density callback never passed it. Its decision asked only "are there enough
# satellites", so eight spacecraft on an analytic atmosphere threaded a loop
# whose body is a 3x3 rotation, a lat/lon conversion and one `exp`, once per
# accepted step, through a persistent-pool round trip per worker.
#
# Heavy means the per-satellite body can reach a native GRAM evaluation or a
# GRAM track-cache/surrogate lookup -- tens of microseconds and up, which is
# what the threaded path was built for and where it is measured to win. Every
# closed-form atmosphere is light. So is the batch pre-fill loop whatever the
# model is: that loop only stages altitude/latitude/longitude and the density
# evaluation itself happens afterwards, on one thread, inside
# `getDensityBatch!`.
#
# `SPACEAGORA_DENSITY_CALLBACK_PARALLEL=on` is unaffected -- an explicit `on`
# forces threads ahead of the guard -- so a caller that wants the dispatch
# measured on light work can still ask for it.
@inline density_model_work_is_heavy(::AbstractDensityModel)::Bool = false
@inline density_model_work_is_heavy(::EnvironmentModels.GRAMAtmosphereModel)::Bool = true
@inline density_model_work_is_heavy(::EnvironmentModels.GRAMAtmosphereModelSurrogate)::Bool = true
@inline density_model_work_is_heavy(m::EnvironmentModels.PassKeyedExponentialAtmosphereModel)::Bool = density_model_work_is_heavy(m.fallback)

"""
    _density_callback_work_is_heavy(p, num_sats) -> Bool

True when at least one satellite's density evaluation is expensive enough to be
worth a threaded dispatch.  Reads the per-satellite model vector when the run
installed one and the configured model otherwise, and treats a run with the
vacuum-predicted GRAM cache enabled as heavy: that path rebuilds a spline over
the look-ahead trajectory inside the callback body.
"""
@inline function _density_callback_work_is_heavy(p, num_sats::Int)::Bool
    env = _callback_env_config(p)
    env.vacuum_gram_cache_enabled && return true
    if p !== nothing && hasproperty(p, :shared_buffers)
        models = p.shared_buffers.density_models
        if !isempty(models)
            limit = min(num_sats, length(models))
            @inbounds for i in 1:limit
                density_model_work_is_heavy(models[i]) && return true
            end
            num_sats <= length(models) && return false
        end
    end
    p === nothing && return false
    return density_model_work_is_heavy(p.args.environment_model.density_model)
end

"""
    Concurrency

Whether the calls of a per-spacecraft component (density model, navigation,
guidance or control model, dynamic effector) for different spacecraft may run at
the same time. `concurrency(component)` returns `Serial()` unless a method says
otherwise.

`PerSpacecraft(; reads=(), writes=())` is the declaration "the call for
spacecraft `i` writes only index `i` of anything the spacecraft share and only
reads the rest". `reads` and `writes` name the shared resources the call
touches, so the engine can apply rules a yes/no cannot express:

- `:density` in `reads`: the call queries the run's density model, so the
  component stays serial in a run whose density model depends on query order.
- `:aero_cache` in `writes`: the call fills the shared per-spacecraft
  aerodynamic cache, so a run may thread only a stack with one such writer.

Declare a model of your own with

    SimulationModel.SimulationCallbacks.concurrency(::MyModel) = PerSpacecraft()

The call must not write state shared between spacecraft (guard that with a lock)
or depend on the order of calls.
"""
abstract type Concurrency end
struct Serial <: Concurrency end
struct PerSpacecraft{R<:Tuple,W<:Tuple} <: Concurrency
    reads::R
    writes::W
end
PerSpacecraft(; reads::Tuple=(), writes::Tuple=()) = PerSpacecraft(reads, writes)

concurrency(::Any) = Serial()
@inline _concurrency_reads(::Serial) = ()
@inline _concurrency_reads(c::PerSpacecraft) = c.reads
@inline _concurrency_writes(::Serial) = ()
@inline _concurrency_writes(c::PerSpacecraft) = c.writes

@inline writes_resource(component, resource::Symbol)::Bool =
    resource in _concurrency_writes(concurrency(component))

# `group_safe` is the answer of the component group's own query
# (`gnc_model_threadsafe`), which users can still override. On top of it, a
# component that reads the density model stays serial in a run whose density
# queries depend on their order. `p.args` is read only for such a component:
# the decision is also taken with `p === nothing` for components that do not.
@inline function _may_thread(component, p, group_safe::Bool)::Bool
    group_safe || return false
    return !(:density in _concurrency_reads(concurrency(component)) &&
             _run_density_history_dependent(p.args))
end

# The per-group queries are the original declarations, kept so existing
# `density_model_threadsafe(::MyModel) = true` methods keep working. Declare
# new models through `concurrency` instead.
@inline density_model_threadsafe(model)::Bool = concurrency(model) isa PerSpacecraft
concurrency(::NoAtmosphereModel) = PerSpacecraft()
concurrency(::EnvironmentModels.ExponentialAtmosphereModel) = PerSpacecraft()
concurrency(::EnvironmentModels.PiecewiseExponentialAtmosphereModel) = PerSpacecraft()
concurrency(::EnvironmentModels.PolynomialFitAtmosphereModel) = PerSpacecraft()
# Owned native-free snapshots (grid and near-surface) are shared read-only during evaluation.
concurrency(::EnvironmentModels._NativeFreeSnapshotModel) = PerSpacecraft()
# GRAM C-wrapper calls are serialized inside getDensity via RuntimeServices.GRAM_LOCK.
concurrency(::EnvironmentModels.GRAMAtmosphereModel) = PerSpacecraft()
concurrency(::EnvironmentModels.GRAMAtmosphereModelSurrogate) = PerSpacecraft()

@inline _is_gram_density_model(model)::Bool =
    model isa EnvironmentModels.GRAMAtmosphereModel ||
    model isa EnvironmentModels.GRAMAtmosphereModelSurrogate

# The wrapper types forward properties to the GRAMSuite core, whose `gram`
# field holds the native GRAM Julia wrapper module. `hasproperty` on a Module
# only sees exported names, so module drivers are probed with `isdefined` —
# the same capability check GRAMSuite itself uses (e.g. for `get_winds_state`).
@inline function _gram_track_trajectory_supported(density_model)::Bool
    _is_gram_density_model(density_model) || return false
    hasproperty(density_model, :gram) || return false
    hasproperty(density_model, :gram_atmosphere) || return false
    gram_driver = try
        getproperty(density_model, :gram)
    catch
        return false
    end
    if gram_driver isa Module
        return isdefined(gram_driver, :generate_trajectory)
    end
    return hasproperty(gram_driver, :generate_trajectory)
end

"""
    _snapshot_callback_env_config() -> CallbackEnvConfig

Resolve every env-derived knob consulted per callback invocation (and per
RHS-side atmosphere sample) into a typed snapshot.  Built once at
run_simulation setup; hot paths read plain struct fields via
`_callback_env_config(p)` instead of re-parsing ENV.
"""
function _snapshot_callback_env_config(; history_dependent::Bool=false, mean_history_dependent::Bool=false,
                                        native_gram::Bool=false)::CallbackEnvConfig
    return CallbackEnvConfig(
        _gram_track_cache_config(),
        _gram_runtime_stats_enabled(),
        _gram_track_cache_ignore_time_window(),
        _gram_track_cache_target_use_j2(),
        _density_freeze_per_step_enabled(history_dependent, mean_history_dependent, native_gram),
        _vacuum_gram_cache_enabled(),
        _vacuum_gram_cache_npoints(),
        _vacuum_gram_cache_horizon_s(),
        _vacuum_gram_cache_deviation_m(),
        _density_callback_parallel_mode(),
        _density_callback_thread_threshold(),
        _density_callback_allow_with_outer(),
        ParallelPolicy.parse_bool_env("SPACEAGORA_DENSITY_CALLBACK_ASSUME_THREADSAFE", false),
        _density_batch_mode(),
        _density_batch_threshold(),
        _gram_isolated_pool_mode(),
        _control_callback_parallel_mode(),
        _control_callback_thread_threshold(),
        _control_callback_allow_with_outer(),
        ParallelPolicy.parse_bool_env("SPACEAGORA_CONTROL_CALLBACK_ASSUME_THREADSAFE", false),
        _thermal_callback_parallel_mode(),
        _thermal_callback_thread_threshold(),
        _thermal_callback_allow_with_outer(),
        history_dependent,
    )
end

# Run-scoped snapshot: resolves the model-dependent knobs from the run's
# configuration as well as ENV.
function _snapshot_callback_env_config(args)::CallbackEnvConfig
    return _snapshot_callback_env_config(;
        history_dependent=_run_density_history_dependent(args),
        mean_history_dependent=_run_density_mean_history_dependent(args),
        native_gram=_run_density_native_gram(args),
    )
end

# Run-scoped snapshot accessor.  Falls back to live ENV parsing when the
# snapshot is unset (hand-constructed ODEParams in unit tests / withenv probes).
@inline function _callback_env_config(p)::CallbackEnvConfig
    if p !== nothing && hasproperty(p, :shared_buffers)
        sb = getproperty(p, :shared_buffers)
        if hasproperty(sb, :callback_env_config)
            cfg = sb.callback_env_config[]
            cfg === nothing || return cfg
        end
    end
    return _snapshot_callback_env_config()
end

# Policy snapshot accessor: `nothing` (→ live reads in thread_policy_decision)
# when the run has not installed a snapshot.
@inline function _policy_env_config(p)::Union{Nothing, PolicyDecisionEnvConfig}
    if p !== nothing && hasproperty(p, :shared_buffers)
        sb = getproperty(p, :shared_buffers)
        if hasproperty(sb, :policy_env_config)
            return sb.policy_env_config[]
        end
    end
    return nothing
end

@inline function _density_batch_enabled(env::CallbackEnvConfig, num_sats::Int)::Bool
    mode = env.density_batch_mode
    if mode == :off
        return false
    elseif mode == :on
        return num_sats > 0
    end
    return num_sats >= env.density_batch_threshold
end

@inline function _gram_isolated_pool_enabled(env::CallbackEnvConfig, num_items::Int)::Bool
    mode = env.gram_isolated_pool_mode
    if mode == :off
        return false
    elseif mode == :on
        return num_items > 0
    end
    return Threads.nthreads() > 1 && num_items >= _GRAM_ISOLATED_POOL_MIN_ITEMS
end

# `heavy_work` defaults to true because the cost of the loop body is a property
# of the call site, not of this function: the callback's batch route stages
# kinematics only, its per-satellite route runs a full density evaluation, and
# the RHS-side atmosphere pre-fill (dynamics_rhs.jl) samples density inline. A
# caller that knows its body is light says so; the default answers the older,
# narrower question -- would the policy thread this if the work were worth
# threading -- and so leaves every existing call site's behavior unchanged.
@inline function _density_callback_thread_decision(
    args::SimulationConfiguration,
    num_sats::Int;
    heavy_work::Bool=true
)
    return _density_callback_thread_decision(nothing, args, num_sats; heavy_work=heavy_work)
end

# `lock_free` is for one caller: the isolated GRAM pool's width
# (density_callbacks/runtime.jl). The `:density_callback` source carries a
# 16-thread minimum budget that exists, by its own comment below, because native
# GRAM is serialized behind the process-wide lock and oversubscribing it wastes
# cycles fighting for that lock. The pool is the thing that takes GRAM off that
# lock -- each worker holds its own instance behind its own lock -- so holding it
# to that floor is circular, and on any process with fewer than 16 threads it
# pins the pool's width to 1, fails the pooled call's own `workers > 1` guard,
# and silently returns the run to the locked path. `:density_callback_lockfree`
# is the source that already exists for exactly this distinction.
@inline function _density_callback_thread_decision(
    p,
    args::SimulationConfiguration,
    num_sats::Int;
    heavy_work::Bool=true,
    lock_free::Bool=false
)
    env = _callback_env_config(p)
    penv = _policy_env_config(p)
    mode = env.density_parallel_mode
    # History-dependent winds: every native query advances the instance's
    # random walk, so the per-satellite loop must issue them in index order.
    # Ahead of the pinned width and of an explicit `on`, which would otherwise
    # make the winds follow thread scheduling. The lock-free caller is the
    # isolated pool, which owns its own instances and declines such winds.
    if env.density_history_dependent && !lock_free
        return (use_threads=false, allotment=1, mode=mode, policy_applied=false, modeled=false, budget=1)
    end
    # A width pinned by the pre-solve sweep (V2) short-circuits the per-call
    # decision. It is only ever set after the static decision below said
    # "thread this", so the thread-safety check has already passed for it.
    # It governs the staging loop only: the sweep times the callback with GRAM
    # serial, so it cannot judge the isolated pool (the lock-free caller), and a
    # pin of 1 would otherwise switch the pool and its trial off for the run.
    if !lock_free && p !== nothing && hasproperty(p, :shared_buffers)
        sb = getproperty(p, :shared_buffers)
        if hasproperty(sb, :density_callback_width)
            w = sb.density_callback_width[]
            if w > 0
                return (use_threads=w > 1, allotment=w, mode=mode, policy_applied=false, modeled=false, budget=w)
            end
        end
    end
    outer_active = penv === nothing ? _callback_outer_parallel_hint() : penv.outer_parallel_active
    allow_with_outer = env.density_allow_with_outer

    model = args.environment_model.density_model
    model_threadsafe = density_model_threadsafe(model)
    if !model_threadsafe && !env.density_assume_threadsafe
        return (use_threads=false, allotment=1, mode=mode, policy_applied=false, modeled=false, budget=1)
    end
    # Native/point GRAM is serialized behind a process-wide lock (GRAM_LOCK), so
    # oversubscribing it below a reasonably high thread count wastes cycles
    # fighting for that lock -- the :density_callback source's 16-thread floor
    # exists for that case. A lock-free model (e.g. GRAMAtmosphereModelSurrogate)
    # has no such cost, so it gets the general default floor instead via a
    # separate source category. The historical rationale is Finding 1 in the
    # private PARALLELIZATION_CURRENT_STATE.md record, the private research archive,
    # October 14, 2026 cleanup snapshot, original path benchmarks/studies/
    # gram_mars_fix_and_constellation_scaling/.
    source = (model isa EnvironmentModels.GRAMAtmosphereModel && !lock_free) ?
        :density_callback : :density_callback_lockfree
    # heavy_only is passed unconditionally: the guard only bites when the caller
    # says the per-satellite body is light, and `:on` overrides it either way.
    # See density_model_work_is_heavy for what "light" costs here.
    # Measured work stands in for the item threshold and the minimum budget.
    # Where the loop's native GRAM calls queue on one lock, the per-item time
    # does not show it, so the site's trial also times serial
    # (`_density_loop_shares_lock`). The isolated pool's own width is its
    # trial's.
    work = lock_free ? ParallelPolicy.NO_ITEM_WORK :
        _region_site(p, :density_callback, () -> _density_loop_shares_lock(p, model)).work
    policy = ParallelPolicy.thread_policy_decision(
        num_sats, penv;
        mode=mode,
        threshold=env.density_thread_threshold,
        outer_active=outer_active,
        allow_with_outer=allow_with_outer,
        heavy_only=true,
        heavy_work=heavy_work,
        source=source,
        work=work,
    )
    return (use_threads=policy.use_threads, allotment=policy.allotment, mode=mode, policy_applied=true,
        modeled=policy.modeled, budget=policy.budget)
end

# Whether the threads of the per-satellite density loop queue on one lock. They
# do for native GRAM unless each satellite has its own instance
# (`SPACEAGORA_GRAM_PER_SAT_INSTANCES=1`, `density_models`, picked per satellite
# by `_density_model_for_sat`) and the lock scope is the model: the default
# scope takes the model's `instance_lock` (SpaceAGORAGRAMSuiteExt `_gram_scoped_lock`),
# and with one shared fallback model every satellite takes the same one. Scope
# `global`, or a library that does not allow concurrent instances, takes the
# process-wide lock instead.
function _density_loop_shares_lock(p, model)::Bool
    model isa EnvironmentModels.GRAMAtmosphereModel || return false
    separate = p !== nothing && hasproperty(p, :shared_buffers) &&
        hasproperty(p.shared_buffers, :density_models) && !isempty(p.shared_buffers.density_models)
    return !(separate && EnvironmentModels._gram_lock_scope() === :model &&
             EnvironmentModels._gram_concurrent_instances_safe(model))
end

# Whether the periodic ticks of `model` (navigation, guidance or control) for
# different spacecraft may run at the same time. Declare custom models with
# `concurrency(::MyModel) = PerSpacecraft()`. `gnc_model_threadsafe` is the
# original declaration and `control_model_threadsafe` its former name for
# control models; both are kept so existing declarations still apply.
@inline gnc_model_threadsafe(model)::Bool = concurrency(model) isa PerSpacecraft
const control_model_threadsafe = gnc_model_threadsafe
concurrency(::BaseThrusterModel) = PerSpacecraft()

# The energy-depletion tick of spacecraft `i` writes only index `i` of the run's
# `AerobrakingEnergyDepletionState` (every flag vector is a byte-addressed
# `Vector{Bool}`, never a `BitVector`), only the links of spacecraft `i`, and
# reads the shared config. Its scratch is task-local, its SPICE and native GRAM
# calls are locked, and its frame lookups read the run's tables. What it cannot
# take is a density model whose answers depend on query order, hence
# `reads=(:density,)`.
concurrency(::_simulation_model_module.AerobrakingEnergyDepletionControlModel) =
    PerSpacecraft(reads=(:density,))

# The guidance tick is the same kernel family on the same state: it writes only
# index `i` of `AerobrakingEnergyDepletionState` (including its
# `targeting_diagnostics` slot), borrows a call-scoped prediction context, and
# allocates its heat-load buffers per call (task-local once SpaceAGORAEDG #26
# lands), so no buffer is shared between spacecraft.
concurrency(::_simulation_model_module.AerobrakingEnergyDepletionGuidanceModel) =
    PerSpacecraft(reads=(:density,))

# The decision for a navigation, guidance or control tick over `num_sats`
# spacecraft. All three share the control settings and policy source.
#
# What a tick of a given model costs is only known by running it, and two EDG
# ticks of 2.4 ms each repay a dispatch where two navigation ticks of
# microseconds do not. So until the model's ticks have measured their
# per-spacecraft work (`work`, `ParallelPolicy.ItemWork`) the control threshold
# decides, and after it the width model does, confirmed by the model's trial
# for this due count (`_run_region!`).
@inline function _gnc_tick_thread_decision(p, model, num_sats::Int; work::ParallelPolicy.ItemWork=ParallelPolicy.NO_ITEM_WORK)
    env = _callback_env_config(p)
    penv = _policy_env_config(p)
    mode = env.control_parallel_mode
    outer_active = penv === nothing ? _callback_outer_parallel_hint() : penv.outer_parallel_active
    allow_with_outer = env.control_allow_with_outer

    model_threadsafe = _may_thread(model, p, gnc_model_threadsafe(model))
    if !model_threadsafe && !env.control_assume_threadsafe
        return (use_threads=false, allotment=1, mode=mode, policy_applied=false, modeled=false, budget=1)
    end
    policy = ParallelPolicy.thread_policy_decision(
        num_sats, penv;
        mode=mode,
        threshold=env.control_thread_threshold,
        outer_active=outer_active,
        allow_with_outer=allow_with_outer,
        source=:control_callback,
        work=work,
    )
    return (use_threads=policy.use_threads, allotment=policy.allotment, mode=mode, policy_applied=true,
        modeled=policy.modeled, budget=policy.budget)
end

# `heavy_work` is a keyword with the same contract as the density version, and
# for the same reason: the thermal callback's per-satellite body reads its
# density from `shared_buffers` rather than evaluating a model
# (`_compute_stage_heat_rates!` is called with `use_buffered_density=true`), so
# what it costs is one `sample_planet_frame` plus one `getHeatRate` per link --
# light for a single-link spacecraft.
#
# Measured on the same 8-spacecraft one-hour shape at 24 threads, alternating
# arms in one process: density and thermal both off, 0.61-0.67 s; density auto
# and thermal off, 0.57-0.62 s; thermal auto, 1.14-2.04 s whichever way density
# is set. All twelve runs produced identical final states. So after the density
# guard the thermal callback is what is left of this shape's inner-threading
# cost, and `get_thermal_callback`'s dispatch is the call site that would have
# to pass its own classification here -- one keyword at
# src/orchestration/simulation/callbacks/thermal_callbacks.jl:82, in a file this change does
# not own. The default stays `true` so that call site's behavior is unchanged
# until someone measures what link count makes the dispatch worth paying for.
@inline function _thermal_callback_thread_decision(p, num_sats::Int; heavy_work::Bool=true)
    env = _callback_env_config(p)
    penv = _policy_env_config(p)
    mode = env.thermal_parallel_mode
    outer_active = penv === nothing ? _callback_outer_parallel_hint() : penv.outer_parallel_active
    allow_with_outer = env.thermal_allow_with_outer
    policy = ParallelPolicy.thread_policy_decision(
        num_sats, penv;
        mode=mode,
        threshold=env.thermal_thread_threshold,
        outer_active=outer_active,
        allow_with_outer=allow_with_outer,
        heavy_only=true,
        heavy_work=heavy_work,
        source=:thermal_callback,
        work=_region_site(p, :thermal_callback).work,
    )
    return (use_threads=policy.use_threads, allotment=policy.allotment, mode=mode, policy_applied=true,
        modeled=policy.modeled, budget=policy.budget)
end
