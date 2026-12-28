@inline function _density_model_for_sat(
    density_models::AbstractVector{<:AbstractDensityModel},
    fallback_model::AbstractDensityModel,
    sat_idx::Int
)
    if sat_idx <= length(density_models)
        return density_models[sat_idx]
    end
    return fallback_model
end

@inline function _density_model_for_sat(p, sat_idx::Int)
    return _density_model_for_sat(
        p.shared_buffers.density_models,
        p.args.environment_model.density_model,
        sat_idx,
    )
end

@inline function _density_batch_model_for_callback(
    density_models::AbstractVector{<:AbstractDensityModel},
    fallback_model::AbstractDensityModel,
    num_sats::Int
)
    if isempty(density_models)
        return fallback_model
    end
    if length(density_models) < num_sats
        return nothing
    end
    first_model = density_models[1]
    @inbounds for i in 2:num_sats
        density_models[i] === first_model || return nothing
    end
    return first_model
end

@inline function _density_batch_model_for_callback(p, num_sats::Int)
    return _density_batch_model_for_callback(
        p.shared_buffers.density_models,
        p.args.environment_model.density_model,
        num_sats,
    )
end

@inline function _gram_isolated_pool_batch_model_for_callback(
    density_models::AbstractVector{<:AbstractDensityModel},
    fallback_model::AbstractDensityModel,
    num_sats::Int
)
    _gram_isolated_pool_enabled(num_sats) || return nothing
    isempty(density_models) || return nothing
    model = fallback_model
    return model isa EnvironmentModels.GRAMAtmosphereModel ? model : nothing
end

@inline function _gram_isolated_pool_batch_model_for_callback(
    env::CallbackEnvConfig,
    density_models::AbstractVector{<:AbstractDensityModel},
    fallback_model::AbstractDensityModel,
    num_sats::Int
)
    _gram_isolated_pool_enabled(env, num_sats) || return nothing
    isempty(density_models) || return nothing
    model = fallback_model
    return model isa EnvironmentModels.GRAMAtmosphereModel ? model : nothing
end

@inline function _gram_isolated_pool_batch_model_for_callback(p, num_sats::Int)
    return _gram_isolated_pool_batch_model_for_callback(
        _callback_env_config(p),
        p.shared_buffers.density_models,
        p.args.environment_model.density_model,
        num_sats,
    )
end

@inline function _gram_batch_elapsed_time(el_time::Float64, idx::Int)::Float64
    return el_time
end

@inline function _gram_batch_elapsed_time(el_time::AbstractVector{<:Real}, idx::Int)::Float64
    return Float64(el_time[idx])
end

# The states native GRAM does not answer: vacuum above 2000 km, and the analytic
# polyfit between the entry interface and 2000 km on a non-keplerian run. Returns
# `nothing` when the query belongs to native GRAM. Every route that serves GRAM
# densities (the in-process scalar path, the isolated pool, the process service)
# must apply this same rule, or the density a spacecraft sees depends on which
# route happened to serve it.
@inline function _gram_local_density_state(
    h::Float64,
    p,
)::Union{Nothing, Tuple{Float64, Float64, SVector{3, Float64}}}
    EI = p.args.environment_model.EI * 1e3
    drag_state = h - EI <= 0.0
    if h > 2000.0e3
        return 0.0, p.args.environment_model.planet.T_ref, SVector{3, Float64}(0.0, 0.0, 0.0)
    elseif !drag_state && !p.args.mission_configuration.keplerian
        return EnvironmentModels.density_polyfit(h, p)
    end
    return nothing
end

@inline function _gram_isolated_pool_density_state(
    model::EnvironmentModels.GRAMAtmosphereModel,
    h::Float64,
    lat::Float64,
    lon::Float64,
    el_time::Float64,
    wind::Bool,
    p,
    model_lock::ReentrantLock
)::Tuple{Float64, Float64, SVector{3, Float64}}
    local_state = _gram_local_density_state(h, p)
    local_state === nothing || return local_state
    return Base.invokelatest(
        EnvironmentModels._gram_core_density_state,
        model.core,
        # The same floor the locked scalar path applies before it calls GRAM
        # (`EM.getDensity(::GRAMAtmosphereModel, ...)` and `EM._gram_point_density`
        # in ext/SpaceAGORAGRAMSuiteExt.jl, both `max(h, -30.0)`). Without it the
        # two paths do not merely differ below -30 m: native GRAM raises
        # "Height below -31 meters. This is an unrecoverable error." and aborts
        # the solve, so a run that reaches the surface -- an entry or a landing --
        # completes on the locked path and dies on the pooled one. Measured
        # directly on this workstation at h = -100 m. At or above -30 m
        # `max(h, -30.0)` returns `h` itself, so nothing that worked before moves
        # by a bit.
        max(h, -30.0),
        lat,
        lon,
        el_time,
        wind,
        model_lock,
        p.args.environment_model.planet.T_ref
    )
end

@inline function _gram_density_cache_for_sat!(
    caches::Vector{Union{Nothing, GramTrackCache}},
    sat_idx::Int
)::GramTrackCache
    if sat_idx <= length(caches)
        cache = @inbounds caches[sat_idx]
        if cache === nothing
            cache = GramTrackCache()
            @inbounds caches[sat_idx] = cache
        end
        return cache
    end
    return GramTrackCache()
end

function _ensure_gram_isolated_pool!(
    p,
    template_model::EnvironmentModels.GRAMAtmosphereModel,
    workers::Int
)::Tuple{Vector{EnvironmentModels.GRAMAtmosphereModel}, Vector{ReentrantLock}}
    shared = p.shared_buffers
    models = shared.gram_isolated_pool_models
    locks = shared.gram_isolated_pool_locks
    if workers <= 0
        return models, locks
    end
    # A pool wider than this call needs is kept: the budget may change during a solve, and
    # nominal clones return the same values whichever worker runs an item.
    rebuild = length(models) < workers || length(locks) < workers
    if rebuild
        empty!(models)
        empty!(locks)
        sizehint!(models, workers)
        sizehint!(locks, workers)
        build_started_ns = time_ns()
        for model in Base.invokelatest(EnvironmentModels._gram_pool_worker_models, template_model, workers)
            _warm_gram_pool_model!(model, template_model)
            push!(models, model)
            push!(locks, ReentrantLock())
        end
        shared.gram_pool_build_s[] = (time_ns() - build_started_ns) * 1e-9
    end
    return models, locks
end

"""
    _warm_gram_pool_model!(model, template_model)

Drive one throwaway evaluation through a freshly created pool instance, on this
thread, before any worker touches it.

A newly constructed GRAM atmosphere takes a one-time initialisation branch on
its first `update()`. On Earth that branch reaches CSPICE
(`EarthAtmosphere.cpp:472-475`, guarded by `if (initializing)`: `getDayOfYear`
and `getStartTime`, both of which call `timout_c`). CSPICE is not thread-safe
and shares a global call-trace stack, so letting N fresh clones take that branch
concurrently on N worker threads corrupts `trcpkg` and aborts the process —
observed as `SPICE(BADSUBSCRIPT) ... jul2gr / trcpkg`.

Steady-state calls do not have this problem: the injected ephemeris state
(`GRAMSuite._gram_apply_user_ephemeris_state!`) keeps GRAM out of CSPICE on
every subsequent update. Only the first call per instance needs serialising,
so paying it once here — inside the pool build, which already runs on a single
thread — is enough, and costs one extra GRAM evaluation per worker.

Errors are swallowed deliberately: this is a warm-up, and a failure here would
also fail on the real call, where it is reported with proper context.
"""
function _warm_gram_pool_model!(
    model::EnvironmentModels.GRAMAtmosphereModel,
    template_model::EnvironmentModels.GRAMAtmosphereModel
)
    try
        Base.invokelatest(
            EnvironmentModels._gram_core_density_state, model.core, 1.0e5, 0.0, 0.0, 0.0, true, model.instance_lock, 200.0
        )
        # The instance is not shared with other threads yet, so no lock is needed here.
        model.first_update_pending[] = false
    catch
        # Non-fatal: see docstring.
    end
    return nothing
end

"""
    _rewarm_reseeded_gram_model!(model)

Warm `model` again after its native perturbation model was reseeded
(`EnvironmentModels.reset_density_model_history!`). GRAM's `setSeed` marks the
atmosphere uninitialized, so without this the next update re-takes the one-time
initialization branch that reaches CSPICE, and pool workers or per-satellite
instances taking it concurrently reintroduce the abort that
[`_warm_gram_pool_model!`](@ref) prevents. The same warm query is issued, so a
reseeded pool or per-satellite instance is again identical to a freshly built
one. It runs under the process-wide GRAM lock as well as the instance's own.
"""
function _rewarm_reseeded_gram_model!(model::EnvironmentModels.GRAMAtmosphereModel)
    lock(tracked_lock(:gram_density)) do
        _warm_gram_pool_model!(model, model)
    end
    return nothing
end

"""
    _gram_isolated_pool_native_count(hs, p) -> Int

How many of the staged altitudes would actually reach native GRAM.

`_gram_isolated_pool_density_state` answers two of them without touching GRAM at
all: above 2000 km it returns vacuum, and above the entry interface on a
non-keplerian run it returns the analytic `density_polyfit`. The pool exists to
spread native GRAM calls; if there are none to spread, building it is pure loss,
and the loss is not small. Measured on this workstation, 1024 spacecraft all
above a 120 km entry interface on a non-keplerian run at 8 threads: 0.19 s
locked against 0.35 s pooled, a factor of 1.83, all of it the four native GRAM
constructions that `_ensure_gram_isolated_pool!` performs before the per-item
gate ever runs.

One pass over the staged altitudes, on the thread that is about to dispatch, is
enough to see that coming. Nothing it decides changes a returned value: both
arms compute the same vacuum and polyfit results for those items. Nominal-wind
comparisons found bit identity for the remaining items.
The automatic route separately excludes history-dependent wind requests.
"""
@inline function _gram_isolated_pool_native_count(hs::AbstractVector{<:Real}, p)::Int
    EI = p.args.environment_model.EI * 1e3
    keplerian = p.args.mission_configuration.keplerian
    count = 0
    @inbounds for i in eachindex(hs)
        h = Float64(hs[i])
        h > 2000.0e3 && continue
        (!(h - EI <= 0.0) && !keplerian) && continue
        count += 1
    end
    return count
end

"""
    _gram_pool_declines_history_dependent_winds(mode, wind, density_model) -> Bool

The wind-history rule shared by both native-GRAM pools (the in-process isolated
pool and the process-backed density service). Each pool runs separate native
instances, and GRAM's perturbed winds are a random walk over each instance's own
call history, so pooled winds cannot reproduce the single locked instance's.

- `:auto` declines a batch that requests winds (`wind=true`) when
  `EnvironmentModels._gram_core_wind_is_history_dependent(core)` holds.
  Density-only batches (`wind=false`, e.g. `EnvironmentModel.wind = false`)
  and nominal-wind batches stay eligible.
- `:on` never declines on this ground: an explicit opt-in accepts separate
  stochastic histories, and wind results can then depend on pool width.
- `:off` is not a pool mode that reaches this check; it returns `false`.
"""
@inline function _gram_pool_declines_history_dependent_winds(
    mode::Symbol,
    wind::Bool,
    density_model::EnvironmentModels.GRAMAtmosphereModel,
)::Bool
    mode === :auto || return false
    wind || return false
    return Base.invokelatest(EnvironmentModels._gram_core_wind_is_history_dependent, density_model.core)::Bool
end

"""
    _gram_pool_declines_history_dependent_mean(mode, density_model; pool_env) -> Bool

Neither the in-process isolated pool nor the process pool can serve a model whose mean density depends on
query history (`EnvironmentModels.density_model_mean_history_dependent`, native
Venus-GRAM): each worker instance keeps its own previous position, so what a
satellite is sampled with would depend on which worker it landed on, and the
result on the pool width. Unlike perturbed winds this is not a stochastic stream
a user can choose to accept.

`:auto` declines and keeps the locked, ordered route. An explicit `:on` is an
error, so a campaign does not silently get different physics than it asked for.
"""
@inline function _gram_pool_declines_history_dependent_mean(
    mode::Symbol,
    density_model::EnvironmentModels.GRAMAtmosphereModel;
    pool_env::String="SPACEAGORA_GRAM_ISOLATED_POOL",
)::Bool
    EnvironmentModels.density_model_mean_history_dependent(density_model) || return false
    mode === :on && throw(ArgumentError(
        "$(pool_env)=on is not supported for Venus-GRAM: its mean density " *
        "depends on the previous query position, which separate pool instances do not share. " *
        "Use $(pool_env)=auto or off (serial or threaded)."))
    return true
end

# `maxlog` cannot be reset between tests, so the once-only guard is explicit.
const _UNSAFE_POOL_WARNED = Threads.Atomic{Bool}(false)

"""
    _gram_isolated_pool_native_items(rhos, Ts, winds, density_model, hs, lats, lons, el_time, wind, p) -> Int

How many native-GRAM items the isolated pool could take from this batch, or 0 if
it must not run at all: not a GRAM model, instances unsafe to run concurrently,
history-dependent mean or winds, mismatched lengths, a single thread, or fewer
than two native items. Explicit `on` throws for a history-dependent mean rather
than decline, and warns once before declining instances that are unsafe to run
concurrently.
"""
@inline function _gram_isolated_pool_native_items(
    rhos, Ts, winds, density_model, hs, lats, lons, el_time, wind::Bool, p
)::Int
    return 0
end

function _gram_isolated_pool_native_items(
    rhos::AbstractVector{Float64},
    Ts::AbstractVector{Float64},
    winds::AbstractVector{SVector{3, Float64}},
    density_model::EnvironmentModels.GRAMAtmosphereModel,
    hs::AbstractVector{<:Real},
    lats::AbstractVector{<:Real},
    lons::AbstractVector{<:Real},
    el_time::Union{Float64, AbstractVector{<:Real}},
    wind::Bool,
    p
)::Int
    n = length(hs)
    env = _callback_env_config(p)
    _gram_isolated_pool_enabled(env, n) || return 0
    if !EnvironmentModels._gram_concurrent_instances_safe(density_model)
        # An explicit `on` that cannot be honored must not pass silently, as
        # Venus's does not (_gram_pool_declines_history_dependent_mean).
        env.gram_isolated_pool_mode === :on && !Threads.atomic_xchg!(_UNSAFE_POOL_WARNED, true) && @warn(
            "SPACEAGORA_GRAM_ISOLATED_POOL=on is ignored for Mars: this libGRAM does not report " *
            "thread-safe instances, and stock Mars-GRAM aborts the process when two threads " *
            "update it. Rebuild GRAM 2.2.0 (GRAMSuite.jl's build), or set " *
            "SPACEAGORA_GRAM_MARS_THREAD_SAFE_LIB=1 if the library is already patched. " *
            "The run keeps the process-wide lock.")
        return 0
    end
    _gram_pool_declines_history_dependent_mean(env.gram_isolated_pool_mode, density_model) && return 0
    # Separate instances advance separate wind histories. Under automatic
    # routing, decline before constructing/warming clones or writing outputs.
    # Both the accepted-step and look-ahead callers then use the locked batch.
    _gram_pool_declines_history_dependent_winds(
        env.gram_isolated_pool_mode, wind, density_model
    ) && return 0
    length(rhos) == n || return 0
    length(Ts) == n || return 0
    length(winds) == n || return 0
    length(lats) == n || return 0
    length(lons) == n || return 0
    if el_time isa AbstractVector{<:Real}
        length(el_time) == n || return 0
    end

    # The minimum is about how much native GRAM work there is, not how many
    # spacecraft there are, so it is applied to the items that would really call
    # GRAM. See `_gram_isolated_pool_native_count`.
    native = _gram_isolated_pool_native_count(hs, p)
    return _gram_isolated_pool_enabled(env, native) ? native : 0
end

# The trial of the budget closest to `budget`, to go on from, or `nothing`. The
# closest, because the best route changes with the count. Keys are bucket + 64 * budget.
function _nearest_route_trial(trials::Dict{Int, Any}, bucket::Int, budget::Int)
    known = [k for k in keys(trials) if k % 64 == bucket]
    return isempty(known) ? nothing : ParallelPolicy.continued(trials[argmin(k -> abs(log2((k ÷ 64) / budget)), known)])
end

"""
    _gram_auto_route_trial(rhos, Ts, winds, density_model, hs, lats, lons, el_time, wind, p)

The `TimedChoice` between `:serial` and `:pool` for this batch under `auto`, or
`nothing` when there is no choice: the mode is explicit (`on`, `off`, or a
forced plan, which `_gram_isolated_pool_mode` folds into the same two values) or
the pool is ineligible.

Switching routes between batches changes no result. With nominal winds and no
history dependence, the pool's clones and the shared instance return
bit-identical values, and the eligibility check excludes the cases where they
would not. The trial therefore only decides speed.

ponytail: one trial per power-of-two bucket of native items, no hysteresis. A
run whose batch size crosses a bucket edge alternates between two verdicts;
smoothing across buckets is a later upgrade if that costs anything measurable.
"""
function _gram_auto_route_trial(rhos, Ts, winds, density_model, hs, lats, lons, el_time, wind::Bool, p)
    _callback_env_config(p).gram_isolated_pool_mode === :auto || return nothing
    native = _gram_isolated_pool_native_items(rhos, Ts, winds, density_model, hs, lats, lons, el_time, wind, p)
    native > 0 || return nothing
    bucket = 8 * sizeof(Int) - leading_zeros(native)
    # One trial per budget as well: a route's cost depends on how many threads
    # the solve runs. A budget new to the solve goes on from the trial
    # of the nearest one. With a trial of its own, about 35 of its first 64 batches ran
    # on the losing route, which made every thread count that the whole-solve
    # search tried look slower than it is (solve_width.jl).
    trials = p.shared_buffers.gram_route_trials
    budget = ParallelPolicy.effective_inner_thread_budget()
    return get!(trials, bucket + 64 * budget) do
        trial = _nearest_route_trial(trials, bucket, budget)
        trial === nothing || return trial
        # Step costs can cycle (the Mars runs' 3 Hz guidance tick lands on every
        # second step), so the routes alternate in blocks of random length and
        # every step after the first of a block is a sample; a fixed block
        # length locks onto any period that divides its cycle.
        ParallelPolicy.TimedChoice([:serial, :pool]; samples=32, warmup=1,
                                   block_lengths=8:24, trim=0.03, seed=bucket)
    end::ParallelPolicy.TimedChoice{Symbol}
end

# ponytail: build-cost default measured once, on trx50: 1.6 s for 32 Earth clones.
# Used before the pool exists; the run's own measured build replaces it after.
const _GRAM_POOL_BUILD_DEFAULT_S = 0.05

# Close the previous entry's sample: its whole step, from its entry to this one.
function _gram_close_step!(p, now_ns::UInt64)
    pending = p.shared_buffers.gram_step_pending[]
    pending === nothing && return nothing
    trial, route, started_ns = pending
    ParallelPolicy.record!(trial, route, (now_ns - started_ns) * 1e-9)
    p.shared_buffers.gram_step_pending[] = nothing
    return nothing
end

"""
    _gram_batch_route(p, trial, workers, t, tspan) -> Symbol

The route for this GRAM batch. No trial means an explicit pool (`on`). A call
with no run to project (`tspan === nothing`) is a stand-in integrator, such as
the pre-solve RHS plan sweep: it runs serial and leaves the trial alone. That
sweep used to end the trial on serial before the solve began, so Mars 1024
never tried a pool 16% faster (trx50 gate, 2026-12-12).
"""
function _gram_batch_route(p, trial, workers::Int, t, tspan)::Symbol
    trial === nothing && return :pool
    tspan === nothing && return :serial
    _gram_trial_prepare!(p, trial, workers, t, tspan)
    return ParallelPolicy.next_option(trial)::Symbol
end

"""
    _gram_trial_prepare!(p, trial, workers, t, tspan)

Before the trial hands out a route: count the batch, project the remaining
batches, and charge the pool's build to its hurdle while the pool is unbuilt
(a built pool's hurdle is zero, so re-checks see only the saving). If serial for the rest of
the run costs less than 3 builds (the earn factor of the process service's
start), the pool is not worth trying and the trial ends on serial.

The step samples are whole-step times, so the serial median here is an upper
bound on the GRAM time the pool could save; the margin and the hurdle test the
saving itself.
"""
function _gram_trial_prepare!(p, trial, workers::Int, t, tspan)
    p.shared_buffers.gram_batches_seen[] += 1
    trial.decision !== nothing && return nothing
    trial.remaining = _gram_remaining_batches(
        t, first(tspan), last(tspan), p.shared_buffers.gram_batches_seen[])
    pool = findfirst(==(:pool), trial.options)
    pool === nothing && return nothing
    built = p.shared_buffers.gram_pool_build_s[]
    build_s = isnan(built) ? _GRAM_POOL_BUILD_DEFAULT_S * workers : built
    # Only an unbuilt pool owes a build. Once it exists the cost is paid, so a
    # re-check must not charge it again (late in a run that would move a
    # winning pool back to serial), and a zero hurdle lets the verdict re-check.
    trial.hurdle[pool] = isnan(built) ? _GRAM_PROCESS_EARN_FACTOR * build_s : 0.0
    # Before building, the bound is the serial GRAM batch time, not the whole
    # step: the pool can save at most the batch. Whole-step time let Earth 256
    # build 32 clones (1.6 s) the saving could not repay; trx50 gate, 2026-12-12.
    if isnan(built) && length(trial.samples[1]) >= trial.nsamples &&
       !_gram_process_earns(p.shared_buffers.gram_serial_batch_s[] * trial.remaining, build_s)
        ParallelPolicy.decide!(trial, first(trial.options))
    end
    return nothing
end

# `auto_pool` is the caller's verdict for `auto` mode: the callback sets it from
# its trial; callers with no trial (the look-ahead refresh) leave it false and
# keep the locked route. Explicit `on` pools regardless.
@inline function _gram_isolated_pool_batch_eval!(
    rhos::AbstractVector{Float64},
    Ts::AbstractVector{Float64},
    winds::AbstractVector{SVector{3, Float64}},
    density_model,
    hs::AbstractVector{<:Real},
    lats::AbstractVector{<:Real},
    lons::AbstractVector{<:Real},
    el_time::Union{Float64, AbstractVector{<:Real}},
    wind::Bool,
    p;
    allotment_hint::Int=max(1, Threads.nthreads()),
    auto_pool::Bool=false
)::Bool
    return false
end

function _gram_isolated_pool_batch_eval!(
    rhos::AbstractVector{Float64},
    Ts::AbstractVector{Float64},
    winds::AbstractVector{SVector{3, Float64}},
    density_model::EnvironmentModels.GRAMAtmosphereModel,
    hs::AbstractVector{<:Real},
    lats::AbstractVector{<:Real},
    lons::AbstractVector{<:Real},
    el_time::Union{Float64, AbstractVector{<:Real}},
    wind::Bool,
    p;
    allotment_hint::Int=max(1, Threads.nthreads()),
    auto_pool::Bool=false
)::Bool
    n = length(hs)
    _gram_isolated_pool_native_items(rhos, Ts, winds, density_model, hs, lats, lons, el_time, wind, p) > 0 || return false
    _callback_env_config(p).gram_isolated_pool_mode === :auto && !auto_pool && return false

    workers = ParallelPolicy.thread_worker_count(n, max(1, allotment_hint))
    workers > 1 || return false

    models, locks = _ensure_gram_isolated_pool!(p, density_model, workers)
    ParallelPolicy.threaded_foreach_worker_persistent(:rhs_gram_batch, n, workers) do worker_id, idx
        model_i = models[worker_id]::EnvironmentModels.GRAMAtmosphereModel
        lock_i = locks[worker_id]
        h = Float64(hs[idx])
        lat = Float64(lats[idx])
        lon = Float64(lons[idx])
        t_i = _gram_batch_elapsed_time(el_time, idx)
        rho_i, T_i, wind_i = _gram_isolated_pool_density_state(model_i, h, lat, lon, t_i, wind, p, lock_i)
        @inbounds begin
            rhos[idx] = rho_i
            Ts[idx] = T_i
            winds[idx] = wind_i
        end
    end
    return true
end
