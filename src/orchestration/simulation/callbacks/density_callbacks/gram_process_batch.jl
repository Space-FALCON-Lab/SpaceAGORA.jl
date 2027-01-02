# Coordinator side of the distributed density service (see
# src/orchestration/parallel/process/density_service.jl for the pool and the worker side).
#
# This file owns two things: installing the Ref hooks ParallelProcess needs to
# build and evaluate a GRAM model without naming EnvironmentModels (it is loaded
# before SimulationModel), and the batched entry point that mirrors
# `_gram_isolated_pool_batch_eval!` so both can sit behind one call site.

# SimulationCallbacks is a nested module with no `using` of its own, and nested
# modules do not inherit their parent's bindings, so ParallelProcess has to be
# named explicitly. Same parentmodule walk environment/ephemerides/planets.jl
# uses for SPICE_LOCK. Safe at include time because src/SpaceAGORA.jl includes
# the parallel routing/process layer before SimulationModel.
# Resolved tolerantly rather than asserted at load time.
#
# Tests and standalone includes can load this callback without the full package
# hierarchy. The parent chain may then end at Main, which has no ParallelProcess.
# Resolve the optional service without preventing the surrounding module from loading.
const ParallelProcess = let root = parentmodule(parentmodule(@__MODULE__))
    isdefined(root, :ParallelProcess) ? getfield(root, :ParallelProcess) : nothing
end

# A worker furnishes only Earth's kernels when it starts, but the ephemeris GRAM
# is given comes from SPICE for the run's planet, so a Mars or Venus worker could
# not build its instance. A recipe without a kernel list (the legacy form)
# furnishes the planet's defaults.
const _Planets = parentmodule(@__MODULE__).Planets

# The recipe carries the coordinator's kernels in load order. Workers that loaded
# only their planet's defaults gave an Earth ephemeris about 1e-10 relative off a
# coordinator that also held the Mars kernels, so the process route stopped being
# bit-identical to serial without failing over.
function _gram_process_recipe(model)
    recipe = deepcopy(model.constructor_kwargs)
    recipe[:spice_kernels] = _Planets._loaded_kernel_files()
    return recipe
end

function _furnish_planet_kernels!(planet_name)::Nothing
    name = lowercase(String(planet_name))
    if name == "earth"
        _Planets.Earth("")
    elseif name == "mars"
        _Planets.Mars("")
    elseif name == "venus"
        _Planets.Venus("")
    elseif name == "titan"
        _Planets.Titan("")
    end
    return nothing
end

"""
    _install_density_service_hooks!()

Wire the model constructor and evaluator into `ParallelProcess`.

`ParallelProcess` is included ahead of `SimulationModel` in `src/SpaceAGORA.jl`,
so it cannot reference `GRAMAtmosphereModel` or `_gram_core_density_state`
directly. Same Ref-injection pattern `density_models.jl` uses to reach the
GRAMSuite extension.
"""
function _install_density_service_hooks!()
    ParallelProcess === nothing && return nothing
    ParallelProcess._DENSITY_SERVICE_BUILD_MODEL_FN[] = (recipe) -> begin
        recipe = copy(recipe)
        kernels = pop!(recipe, :spice_kernels, nothing)
        kernels === nothing ? _furnish_planet_kernels!(get(recipe, :planet_name, "earth")) :
            _Planets._load_kernel_files!(kernels)
        EnvironmentModels.GRAMAtmosphereModel(; recipe...)
    end
    ParallelProcess._DENSITY_SERVICE_EVAL_FN[] =
        (model, h, lat, lon, el, wind, vacT) -> Base.invokelatest(
            EnvironmentModels._gram_core_density_state, model.core, Float64(h), Float64(lat), Float64(lon), Float64(el),
            wind, model.instance_lock, Float64(vacT),
        )
    return nothing
end

"""
    _gram_process_pool_mode() -> Symbol

`SPACEAGORA_GRAM_PROCESS_POOL`: `auto` (default), `on` or `off`.

- `off`: never used.
- `auto`: the density callback starts the pool only when it will repay its
  startup (`_gram_process_consider!`): after the in-process trial has decided,
  when the run's projected remaining GRAM time is at least
  `_GRAM_PROCESS_EARN_FACTOR` times the estimated startup. The pool is then
  timed against the decided route and kept only if it is faster. Only the
  per-step density callback takes this route under `auto`; the RHS prefill
  keeps the in-process path. It is used only when the batch's winds do not
  depend on native call history. Each worker process runs its own native GRAM
  instance, and GRAM's perturbed winds are a random walk over each instance's
  own calls, so workers cannot reproduce the single locked instance's winds.
  A batch that requests winds while
  `EnvironmentModels._gram_core_wind_is_history_dependent(core)` holds
  (`SPACEAGORA_GRAM_WIND_MODE=perturbed`; the default `auto` selects nominal
  winds, which do not depend on history) keeps the in-process path. Density-only batches, including every
  batch of a run with `EnvironmentModel.wind = false`, and nominal-wind batches
  stay eligible. Same rule as the isolated pool
  (`_gram_pool_declines_history_dependent_winds`).
- `on`: used for any batch size, including history-dependent winds. This is an
  explicit opt-in to separate stochastic histories: with perturbed winds the
  winds, and therefore the trajectory, change and can depend on the worker
  count.
"""
@inline function _gram_process_pool_mode()::Symbol
    route = ParallelPolicy.forced_plan().gram_route
    route === nothing || return route === :process ? :on : :off
    return ParallelPolicy.parse_parallel_mode_env("SPACEAGORA_GRAM_PROCESS_POOL"; default="auto")
end

@inline function _gram_process_pool_workers()::Int
    raw = strip(get(ENV, "SPACEAGORA_GRAM_PROCESS_POOL_WORKERS", ""))
    isempty(raw) && return max(1, Sys.CPU_THREADS ÷ 2)
    parsed = tryparse(Int, raw)
    return parsed === nothing ? max(1, Sys.CPU_THREADS ÷ 2) : max(1, parsed)
end

# ---------------------------------------------------------------------------
# Earned start under `auto`: the pool starts only when the run is long enough to
# repay it. This factor is this file's own; the campaign dispatcher no longer has one.
# ---------------------------------------------------------------------------
const _GRAM_PROCESS_EARN_FACTOR = 3.0
# ponytail: a fixed share of the run before projecting; project from the recent
# step size if runs with long ramp-ups need the service sooner.
const _GRAM_PROCESS_PROJECTION_SPAN = 0.05

# ponytail: startup defaults measured once, on trx50 (64 logical CPUs), 2026-12-11,
# W = 1..30: workers up 9 s + 0.14 s per worker, sequential model install ~1.0 s
# per worker, so 9.0 + 1.15 W. Record: JAIS-2026-SpaceAGORA
# data/raw/gram_pool_cold_start_20261211/README.md. Other machines differ; the
# first real start in a process replaces this with its own measurement.
@inline _gram_process_startup_default(width::Int)::Float64 = 9.0 + 1.15 * width

# Guards the two tables below: the callback runs once per integrator and a
# campaign may run many integrators in one process.
const _GRAM_PROCESS_LOCK = ReentrantLock()
const _GRAM_PROCESS_MEASURED_S = Dict{Int, Float64}()           # width => last measured start
# recipe => the width fixed at its first start, and whether that start is still
# running. It records that a start was begun, not that the pool is up: the pool
# can be shut down or lose workers afterwards, so readiness is asked of
# ParallelProcess (`_gram_process_ready`).
const _GRAM_PROCESS_STARTS = Dict{AbstractDict, @NamedTuple{width::Int, starting::Bool}}()

"""
    _gram_process_width() -> Int

The earned pool's worker count: the configured count, capped by what fits in
memory beside the workers already alive (about 1.6 GB each).
"""
function _gram_process_width()::Int
    alive = length(ParallelProcess.density_process_pool().workers)
    cap = ParallelPolicy.ParallelProfiles.memory_worker_cap(resident=alive)
    return max(1, min(_gram_process_pool_workers(), cap))
end

"""
    _gram_process_startup_estimate(width, warm) -> Float64

Seconds a start would take: 0 if `warm`, else the last start measured in this
process for `width`, else the trx50 default.
"""
function _gram_process_startup_estimate(width::Int, warm::Bool)::Float64
    warm && return 0.0
    measured = lock(() -> get(_GRAM_PROCESS_MEASURED_S, width, NaN), _GRAM_PROCESS_LOCK)
    return isnan(measured) ? _gram_process_startup_default(width) : measured
end

"""
    _gram_process_earns(remaining_s, startup_s) -> Bool
"""
@inline _gram_process_earns(remaining_s::Real, startup_s::Real)::Bool =
    remaining_s >= _GRAM_PROCESS_EARN_FACTOR * startup_s

# ponytail: remaining batches assume the batch rate per mission second so far
# continues to the end of tspan. A run that ends early on an event or slows down
# (denser atmosphere, smaller steps) is misjudged; project from the recent rate
# if that shows up.
function _gram_remaining_batches(t, t_start, t_end, batches_so_far::Int)::Float64
    t > t_start && t_end > t || return 0.0
    return (t_end - t) / (t - t_start) * batches_so_far
end

# The width the recipe's start was given, 0 if none was begun. Fixed at the first
# start: the memory cap behind `_gram_process_width` moves from batch to batch.
_gram_process_started_width(recipe)::Int =
    lock(() -> get(_GRAM_PROCESS_STARTS, recipe, (width=0, starting=false)).width, _GRAM_PROCESS_LOCK)

"""
    _gram_process_ready(recipe) -> Bool

Whether the pool is up for `recipe` now: a start finished and ParallelProcess
still has that many workers with the model installed. A shut-down pool is not
ready, whatever the starts table says.
"""
function _gram_process_ready(recipe)::Bool
    rec = lock(() -> get(_GRAM_PROCESS_STARTS, recipe, nothing), _GRAM_PROCESS_LOCK)
    return rec !== nothing && !rec.starting &&
           ParallelProcess.density_workers_ready(rec.width, recipe)
end

"""
    _gram_process_start!(recipe, width; ensure=ParallelProcess.ensure_density_workers!)
        -> Union{Nothing, Task}

Start the pool in the background and return its task, or `nothing` if a start
for this recipe is running or its pool is still up, so concurrent callers start
it once. The first start fixes the recipe's width; a restart after the pool was
shut down reuses it. The callback never waits for it. A failure is recorded
against the recipe (`record_density_service_failure!`), which stops later attempts.
"""
function _gram_process_start!(recipe, width::Int; ensure=ParallelProcess.ensure_density_workers!)
    started = lock(_GRAM_PROCESS_LOCK) do
        rec = get(_GRAM_PROCESS_STARTS, recipe, nothing)
        if rec !== nothing
            rec.starting && return nothing
            ParallelProcess.density_workers_ready(rec.width, recipe) && return nothing
            width = rec.width
        end
        _GRAM_PROCESS_STARTS[recipe] = (width=width, starting=true)
        return width
    end
    started === nothing && return nothing
    width = started
    return Threads.@spawn begin
        started_ns = time_ns()
        workers = try
            ensure(width; constructor_kwargs=recipe)
        catch err
            ParallelProcess.record_density_service_failure!(recipe, sprint(showerror, err))
            Int[]
        end
        if isempty(workers)
            ParallelProcess.record_density_service_failure!(recipe, "no density worker could build the model")
        end
        lock(_GRAM_PROCESS_LOCK) do
            isempty(workers) || (_GRAM_PROCESS_MEASURED_S[width] = (time_ns() - started_ns) / 1.0e9)
            _GRAM_PROCESS_STARTS[recipe] = (width=width, starting=false)
        end
    end
end

# The run's end time is what the projection needs; a stand-in integrator without
# a solution (unit tests) has none, and the process service then declines.
_gram_integrator_tspan(integrator) =
    hasproperty(integrator, :sol) ? integrator.sol.prob.tspan : nothing

"""
    _gram_process_consider!(p, bucket, trial, density_model, wind, t, tspan; start=_gram_process_start!)

Called by the density callback each batch. Once the bucket's in-process `trial`
has decided, project the run's remaining GRAM time from the decided route's
median step time and start the pool if that is at least
`_GRAM_PROCESS_EARN_FACTOR` times the startup. When the pool is ready, restart
the trial to time `:process` against the decided route.
"""
function _gram_process_consider!(p, trial, density_model, wind::Bool, t, tspan; start=_gram_process_start!)
    ParallelProcess === nothing && return nothing
    tspan === nothing && return nothing
    trial.decision === nothing && return nothing
    :process in trial.options && return nothing
    _gram_process_pool_mode() === :auto || return nothing
    ParallelPolicy.outer_parallel_active() && return nothing
    density_model isa EnvironmentModels.GRAMAtmosphereModel || return nothing
    density_model.constructor_kwargs === nothing && return nothing
    _gram_process_pool_declines(:auto, wind, density_model) && return nothing
    # The projection scales the batches so far by the time ratio, and the
    # integrator's first steps are short, so early on it overstates the rest of
    # the run many times over: Mars and Earth 1024 started 64 workers for a run
    # of about 40 s (trx50 gate, 2026-12-12). Wait for a share of the span.
    # Asking copies the model's recipe and reads the free memory, so a run that
    # did not earn the service is asked again only when its batches have doubled.
    batches = p.shared_buffers.gram_batches_seen[]
    ask = batches >= p.shared_buffers.gram_process_ask_at[] &&
        t - first(tspan) >= _GRAM_PROCESS_PROJECTION_SPAN * (last(tspan) - first(tspan))
    ask || !isempty(_GRAM_PROCESS_STARTS) || return nothing
    recipe = _gram_process_recipe(density_model)
    ParallelProcess.density_service_failed(recipe) && return nothing

    if _gram_process_ready(recipe)
        # Three batches of each route; process is kept only if 10% faster.
        ParallelPolicy.restart!(trial, [trial.decision, :process])
        return nothing
    end
    ask || return nothing
    started_width = _gram_process_started_width(recipe)
    width = started_width > 0 ? started_width : _gram_process_width()
    # The service can save at most the GRAM batch, not the whole step (the step
    # holds the guidance tick and the RHS too), as in `_gram_trial_prepare!`.
    batch_s = min(ParallelPolicy.decided_median(trial), p.shared_buffers.gram_serial_batch_s[])
    remaining_s = batch_s *
        _gram_remaining_batches(t, first(tspan), last(tspan), batches)
    warm = ParallelProcess.density_workers_ready(width, recipe)
    if _gram_process_earns(remaining_s, _gram_process_startup_estimate(width, warm))
        start(recipe, width)
    else
        p.shared_buffers.gram_process_ask_at[] = 2 * batches
    end
    return nothing
end

# Each worker process keeps its own native history, so the process pool takes
# the isolated pool's rules for history-dependent winds and mean density.
@inline function _gram_process_pool_declines(mode::Symbol, wind::Bool, model)::Bool
    return _gram_pool_declines_history_dependent_mean(mode, model; pool_env="SPACEAGORA_GRAM_PROCESS_POOL") ||
           _gram_pool_declines_history_dependent_winds(mode, wind, model)
end

# Under `auto` the callback decides per batch (`auto_process`, from its trial);
# callers with no trial (the RHS prefill) keep the in-process path.
@inline function _gram_process_pool_enabled(auto_process::Bool=false)::Bool
    # No ParallelProcess in this module graph (standalone include): the service
    # cannot run, so it declines rather than erroring.
    ParallelProcess === nothing && return false
    mode = _gram_process_pool_mode()
    mode === :off && return false
    # Never nest inside an outer process split: those workers already own the
    # cores this pool would spawn onto, and the two pools would oversubscribe
    # each other. Same arbitration SPACEAGORA_OUTER_PARALLEL_ACTIVE performs for
    # the inner thread budget.
    ParallelPolicy.outer_parallel_active() && return false
    mode === :on && return true
    return auto_process
end

"""
    _gram_process_pool_batch_eval!(rhos, Ts, winds, density_model,
                                   hs, lats, lons, el_time, wind, p; auto_process=false) -> Bool

Answer a whole batch of density queries from the distributed density service.

Returns `true` if the batch was served and the output arrays are filled, `false`
if the service declined (disabled, `auto` without `auto_process`, history-dependent winds
under `auto` (see `_gram_process_pool_mode`), nested inside an outer
process split, no live workers, a non-native-GRAM model, an unknown recipe, or a
recipe the service is remembered as unable to serve), in which case the caller
must fall through to its existing path. Never throws on a service-level failure:
a density service that cannot answer must degrade to the in-process path, not
fail the solve.

A recipe whose worker setup or batch failed is remembered
(`ParallelProcess.record_density_service_failure!`), so later batches with an
equal recipe decline at once instead of rebuilding native models on every
worker at every RHS evaluation. `ParallelProcess.clear_density_service_failures!`
or `shutdown_density_workers!` makes the service try again.

`auto_process` is the callback's verdict for `auto` mode, as `auto_pool` is for
the isolated pool.

Signature deliberately mirrors `_gram_isolated_pool_batch_eval!` so the two can
sit behind a single call site.
"""
function _gram_process_pool_batch_eval!(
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
    auto_process::Bool=false,
)::Bool
    density_model isa EnvironmentModels.GRAMAtmosphereModel || return false
    density_model.constructor_kwargs === nothing && return false
    n = length(hs)
    _gram_process_pool_enabled(auto_process) || return false
    _gram_process_pool_declines(_gram_process_pool_mode(), wind, density_model) && return false

    recipe = _gram_process_recipe(density_model)
    ParallelProcess.density_service_failed(recipe) && return false

    # Under `auto` the callback never waits for the start: a pool that is not
    # up (never started, shut down, workers lost) declines to the in-process
    # route. Explicit `on` starts it here, synchronously.
    auto_process && !_gram_process_ready(recipe) && return false
    workers = try
        ParallelProcess.ensure_density_workers!(
            auto_process ? _gram_process_started_width(recipe) : _gram_process_pool_workers();
            constructor_kwargs=recipe
        )
    catch err
        if ParallelProcess.record_density_service_failure!(recipe, sprint(showerror, err))
            @warn "Density service unavailable; falling back to the in-process path for this recipe until clear_density_service_failures! or a pool restart." exception=(err, catch_backtrace())
        end
        return false
    end
    if isempty(workers)
        if ParallelProcess.record_density_service_failure!(recipe, "no density worker could build the model")
            @warn "No density worker could build the GRAM model; falling back to the in-process path for this recipe until clear_density_service_failures! or a pool restart." planet=get(recipe, :planet_name, nothing)
        end
        return false
    end

    # The service must answer exactly what the in-process path answers: vacuum
    # and polyfit points are filled here, and only native-GRAM points travel.
    # (Written before dispatch; a failed dispatch returns false and the caller's
    # fallback path rewrites every index.)
    n == 0 && return false
    gram_idx = Int[]
    @inbounds for i in 1:n
        local_state = _gram_local_density_state(Float64(hs[i]), p)
        if local_state === nothing
            push!(gram_idx, i)
        else
            rhos[i], Ts[i], winds[i] = local_state
        end
    end
    isempty(gram_idx) && return true

    hs_f = Float64[max(Float64(hs[i]), -30.0) for i in gram_idx]
    lats_f = Float64[lats[i] for i in gram_idx]
    lons_f = Float64[lons[i] for i in gram_idx]
    els_f = Float64[_gram_batch_elapsed_time(el_time, i) for i in gram_idx]

    ranges = ParallelProcess.density_service_partition(length(gram_idx), length(workers))
    isempty(ranges) && return false

    results = ParallelProcess.density_service_dispatch(
        workers, ranges, hs_f, lats_f, lons_f, els_f, wind,
        p.args.environment_model.planet.T_ref; constructor_kwargs=recipe,
    )
    if results === nothing
        # density_service_dispatch already warned per failed range.
        ParallelProcess.record_density_service_failure!(recipe, "a density worker failed on a batch")
        return false
    end

    @inbounds for (k, rng) in enumerate(ranges)
        (rho_k, T_k, wx, wy, wz) = results[k]
        for (j, m) in enumerate(rng)
            i = gram_idx[m]
            rhos[i] = rho_k[j]
            Ts[i] = T_k[j]
            winds[i] = SVector{3, Float64}(wx[j], wy[j], wz[j])
        end
    end
    return true
end

"""
    _rhs_density_service_candidate(p, num_sats) -> Bool

Whether the RHS atmosphere prefill may be served by the distributed density
service for this solve.

Checked once per prefill pass, before the planet-frame loop, so the decision is
uniform across satellites within a derivative evaluation.

It also applies the process pool's wind-history rule
(`_gram_process_pool_mode`) to the run's `EnvironmentModel.wind`.

The track-cache guard matters: `_density_state_from_kinematics!` keeps
per-satellite interpolation state when the GRAM track cache is on, and a batched
query has no way to advance it. Track cache defaults to `off`, so the common
native-GRAM configuration is eligible.
"""
@inline function _rhs_density_service_candidate(p, num_sats::Int; auto_process::Bool=false)::Bool
    num_sats > 0 || return false
    # Field reads first: this runs every RHS call, while the pool switch parses
    # ENV and the failure check locks and looks up a recipe. None of those has a
    # side effect, so a run that is frozen or holds per-satellite state skips them.
    model = p.args.environment_model.density_model
    model isa EnvironmentModels.GRAMAtmosphereModel || return false
    model.constructor_kwargs === nothing && return false
    _rhs_gram_prefill_unfrozen(p) || return false
    _gram_process_pool_enabled(auto_process) || return false
    # Same wind-history rule the batch evaluator applies, checked here so a
    # run whose winds exclude the service does not stage a batch every RHS.
    _gram_process_pool_declines(
        _gram_process_pool_mode(), EnvironmentModels._environment_wind_enabled(p), model
    ) && return false
    ParallelProcess.density_service_failed(_gram_process_recipe(model)) && return false
    return true
end

# What every batched per-stage GRAM route (service or in-process pool) needs
# from the run, whatever the route: the RHS must be reading its own samples, and
# nothing may hold per-satellite state a batched query cannot advance.
@inline function _rhs_gram_prefill_unfrozen(p)::Bool
    cb_env = _callback_env_config(p)
    # Under the per-step freeze the RHS reads the sample the density callback
    # took at the accepted step (and that callback already batches through the
    # service); refreshing the buffers at every stage would replace it.
    cb_env.density_freeze_per_step && return false
    model = p.args.environment_model.density_model
    _gram_track_cache_enabled(cb_env.gram_track_cache, model) && return false
    # The vacuum-predicted cache keeps a per-satellite spline that a batched
    # query cannot advance, same reason the track cache disqualifies a run.
    cb_env.vacuum_gram_cache_enabled && return false
    # Per-satellite density model instances mean per-satellite native handles;
    # the batch routes build their instances from one template and cannot
    # reproduce a heterogeneous set. This is also what keeps the persat arm
    # (`SPACEAGORA_GRAM_PER_SAT_INSTANCES=1`) on its own path.
    isempty(p.shared_buffers.density_models) || return false
    # The naive perturbation control reads the coordinator's own mean instance
    # after its last update, which a worker-served query never makes, so that mode
    # cannot be represented here and keeps the per-satellite path. The step and
    # pass factors are applied to the served results (_rhs_density_service_fill!).
    _installed_gram_perturbation_mode(p) === :naive_rhs && return false
    return true
end

"""
    _rhs_gram_pool_candidate(p, num_sats) -> Bool

Whether the RHS atmosphere prefill may be served by the in-process clone pool:
the same eligibility the density callback applies to its own pooled batch.
"""
function _rhs_gram_pool_candidate(p, num_sats::Int)::Bool
    num_sats > 0 || return false
    model = p.args.environment_model.density_model
    model isa EnvironmentModels.GRAMAtmosphereModel || return false
    env = _callback_env_config(p)
    _gram_isolated_pool_enabled(env, num_sats) || return false
    EnvironmentModels._gram_concurrent_instances_safe(model) || return false
    _gram_pool_declines_history_dependent_mean(env.gram_isolated_pool_mode, model) && return false
    _gram_pool_declines_history_dependent_winds(
        env.gram_isolated_pool_mode, EnvironmentModels._environment_wind_enabled(p), model
    ) && return false
    return _rhs_gram_prefill_unfrozen(p)
end

"""
    _rhs_gram_prefill_route(p, num_sats) -> Symbol

Which route serves this RHS evaluation's atmosphere prefill: `:pool`,
`:process` (explicit `on`), `:auto_process` (the trial's verdict), or `:serial`
(no prefill; each satellite queries GRAM itself).

The route is the one the density callback's trial handed the current step
(`gram_step_pending`). The callback fires at every accepted step in per-stage
mode too, and the trial's sample is the whole step from one callback entry to
the next, so every RHS stage of that step -- the prefills included -- is
inside the sample of the route they ran on. The prefill therefore needs no
trial of its own, and no second clock.

Without a pending step (explicit `on`, or the callback declined) the explicit
mode decides: `SPACEAGORA_GRAM_ISOLATED_POOL=on` pools, anything else is serial
unless the process service is explicitly on.
"""
function _rhs_gram_prefill_route(p, num_sats::Int)::Symbol
    pending = p.shared_buffers.gram_step_pending[]
    verdict = pending === nothing ?
        (_callback_env_config(p).gram_isolated_pool_mode === :on ? :pool : :serial) :
        pending[2]::Symbol
    verdict === :pool && _rhs_gram_pool_candidate(p, num_sats) && return :pool
    if _rhs_density_service_candidate(p, num_sats; auto_process=(verdict === :process))
        # `:auto_process` is the trial's verdict for `auto`; plain `:process`
        # is the explicit `on`, which needs no verdict.
        return verdict === :process ? :auto_process : :process
    end
    return :serial
end

"""
    _rhs_density_service_fill!(p, t, num_sats, alts, lats, lons) -> Bool

Fill the shared density/temperature/wind buffers for every active satellite from
the distributed density service, using planet-frame values the caller has
already computed. Returns `false` if the service declined or failed so the caller
can fall back. Native-query slots remain untouched on failure; vacuum and
analytic-fallback slots may already contain their locally computed values.

Queries carry the current `(alt, lat, lon, t)` and an owned construction recipe,
including epoch and resolved paths. Workers reuse a model only for the same
recipe and select it atomically with each batch. This preserves construction
settings, not the coordinator's evolved native random state or manual handle
mutations; it does not promise stochastic equality with in-process evaluation.
Raw-core wrappers with unknown recipes decline before any worker is requested.

Inactive satellites are excluded from the dispatch rather than sent with stale
buffer contents: their planet frames were never computed this pass, so their
`alt/lat/lon` slots hold whatever the previous step left, and feeding those to
native GRAM invites a domain error for a result nothing will read.
"""
function _rhs_density_service_fill!(
    p, t::Float64, num_sats::Int,
    alts::Vector{Float64}, lats::Vector{Float64}, lons::Vector{Float64};
    route::Symbol=:process,
)::Bool
    # Replicates _gram_isolated_pool_density_state's per-satellite gate exactly.
    # That gate decides, before any native call, whether a satellite gets a
    # native GRAM query at all: above 2000 km the model returns vacuum, and above
    # the entry interface on a non-keplerian run it returns the analytic
    # density_polyfit instead. Dispatching those to the service would not merely
    # waste a round trip -- it would return *different numbers* than the
    # in-process path, which is the difference between a speedup and a wrong
    # answer. Only the satellites that would really have called GRAM are sent.
    planet = p.args.environment_model.planet
    T_ref = planet.T_ref
    EI = p.args.environment_model.EI * 1e3
    keplerian = p.args.mission_configuration.keplerian
    zero_wind = SVector{3, Float64}(0.0, 0.0, 0.0)

    gram_idx = Int[]
    sizehint!(gram_idx, num_sats)
    @inbounds for i in 1:num_sats
        p.is_active[i] || continue
        h = alts[i]
        isfinite(h) || return false
        if h > 2000.0e3
            _write_density_buffers!(p, i, 0.0, T_ref, zero_wind, t)
        elseif (h - EI > 0.0) && !keplerian
            rho, T, w = EnvironmentModels.density_polyfit(h, p)
            _write_density_buffers!(p, i, rho, T, w, t)
        else
            push!(gram_idx, i)
        end
    end
    isempty(gram_idx) && return true

    n = length(gram_idx)
    q_alt = Vector{Float64}(undef, n)
    q_lat = Vector{Float64}(undef, n)
    q_lon = Vector{Float64}(undef, n)
    @inbounds for (j, i) in enumerate(gram_idx)
        q_alt[j] = alts[i]
        q_lat[j] = lats[i]
        q_lon[j] = lons[i]
    end

    rhos = Vector{Float64}(undef, n)
    Ts = Vector{Float64}(undef, n)
    winds = Vector{SVector{3, Float64}}(undef, n)
    model = p.args.environment_model.density_model
    wind = EnvironmentModels._environment_wind_enabled(p)
    served = route === :pool ?
        _gram_isolated_pool_batch_eval!(
            rhos, Ts, winds, model, q_alt, q_lat, q_lon, t, wind, p;
            # lock_free: each pool worker owns its instance, as in the callback.
            allotment_hint=_density_callback_thread_decision(
                p, p.args, n; heavy_work=true, lock_free=true).allotment,
            auto_pool=true,
        ) :
        _gram_process_pool_batch_eval!(
            rhos, Ts, winds, model, q_alt, q_lat, q_lon, t, wind, p;
            auto_process=(route === :auto_process),
        )
    # Partial credit is not available: satellites handled locally above already
    # have their buffers written, but those writes are identical to what the
    # fallback would produce, so re-running the per-satellite pass over all of
    # them is correct, just redundant for a few.
    served || return false

    # The workers return mean states; give them the same opt-in perturbation
    # factor the per-satellite path applies (unchanged values when no mode is
    # installed, and above the entry interface).
    @inbounds for (j, i) in enumerate(gram_idx)
        rho_i, T_i, wind_i = _apply_gram_density_perturbation(p, i, t, alts[i], rhos[j], Ts[j], winds[j])
        _write_density_buffers!(p, i, rho_i, T_i, wind_i, t)
    end
    return true
end
