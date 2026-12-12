# ParallelProfiles names arrive from the SimulationCampaigns module header so
# that monte_carlo.jl (included first) can annotate its adaptive keywords.
using ..SimulationModel: SimulationConfiguration, EnvironmentModels, ParallelPolicy

function _campaign_density_family(density_model)::String
    if density_model isa EnvironmentModels.NoAtmosphereModel
        return "none"
    elseif density_model isa EnvironmentModels.GRAMAtmosphereModelSurrogate
        return "gram_surrogate"
    elseif density_model isa EnvironmentModels.GRAMAtmosphereModel
        return "gram_point"
    elseif density_model isa EnvironmentModels.ExponentialAtmosphereModel
        return "exponential"
    elseif density_model isa EnvironmentModels.PolynomialFitAtmosphereModel
        return "polyfit"
    elseif density_model isa EnvironmentModels.NRLMSISE00AtmosphereModel
        return "nrlmsise00"
    end
    return lowercase(string(nameof(typeof(density_model))))
end

"""
    campaign_route_features(; samples, n_sats=1, density_family="unknown",
                            mission_time_s=0.0) -> OuterRouteFeatures
    campaign_route_features(args::SimulationConfiguration; samples,
                            n_sats=length(args.dynamics_model.spacecraft)) -> OuterRouteFeatures

Build the [`OuterRouteFeatures`](@ref) describing a campaign workload for
campaign planning (`threads=:auto` in [`run_monte_carlo`](@ref)
and [`run_constellation_ensemble`](@ref)).

`samples` is the campaign sample count (Monte Carlo seeds or ensemble members)
and `n_sats` the per-sample satellite count. The `SimulationConfiguration`
method additionally derives the density-model family, mission length,
orientation flag, and effector counts from `args`. [`outer_route_signature`](@ref)
buckets the features, so campaigns with the same shape share a planner
signature.

Campaign features always carry the `"montecarlo"` routing category: the other
categories' default-route rules answer for a single coupled simulation (inner
versus outer split), not for a sample fan-out, and can leave the adaptive
runner without a feasible default. The adaptive path also normalizes any
caller-provided `route_features` to this category before routing and recording.
"""
function campaign_route_features(;
    samples::Integer,
    n_sats::Integer=1,
    density_family::AbstractString="unknown",
    mission_time_s::Real=0.0
)::OuterRouteFeatures
    samples >= 0 || throw(ArgumentError("campaign_route_features samples must be >= 0; got $(samples)."))
    n_sats >= 1 || throw(ArgumentError("campaign_route_features n_sats must be >= 1; got $(n_sats)."))
    return OuterRouteFeatures(
        category="montecarlo",
        n_sats=Int(n_sats),
        mission_time_s=Float64(mission_time_s),
        density_family=String(density_family),
        montecarlo_samples=Int(samples)
    )
end

function campaign_route_features(
    args::SimulationConfiguration;
    samples::Integer,
    n_sats::Integer=length(args.dynamics_model.spacecraft)
)::OuterRouteFeatures
    samples >= 0 || throw(ArgumentError("campaign_route_features samples must be >= 0; got $(samples)."))
    n_sats >= 1 || throw(ArgumentError("campaign_route_features n_sats must be >= 1; got $(n_sats)."))
    spacecraft = args.dynamics_model.spacecraft
    per_sat_links = isempty(spacecraft) ? 1 : maximum(sc -> max(1, length(sc.links)), spacecraft)
    # A per-sample view (n_sats below the constellation size, e.g. ensemble
    # members) carries one satellite's links; the full-constellation view sums them.
    n_links = if Int(n_sats) >= length(spacecraft)
        max(1, sum(sc -> length(sc.links), spacecraft; init=0))
    else
        per_sat_links
    end
    control_effector_count = length(args.control_model.control_effectors)
    density_family = _campaign_density_family(args.environment_model.density_model)
    features = OuterRouteFeatures(
        category="montecarlo",
        n_sats=Int(n_sats),
        n_links=n_links,
        max_links_per_sat=per_sat_links,
        mission_time_s=Float64(args.mission_configuration.mission_time),
        has_control=control_effector_count > 0,
        orientation_on=args.mission_configuration.orientation_sim,
        density_family=density_family,
        dt_max_orbit_s=Float64(args.integration_tolerances.dt_max_orbit),
        gram_surrogate_enabled=density_family == "gram_surrogate",
        control_effector_count=control_effector_count,
        dynamic_effector_count=length(args.dynamics_model.dynamic_effectors),
        montecarlo_samples=Int(samples)
    )
    return features
end

function _campaign_route_tuning()::OuterRouteTuning
    # Campaign runners can route to a real :process backend (ParallelProcess),
    # so the default thresholds apply unmodified. The pool's alive workers are
    # declared so the memory-aware caps do not re-charge their footprint.
    return OuterRouteTuning(process_workers_resident=length(campaign_process_pool().workers))
end

function _campaign_features_for_routing(f::OuterRouteFeatures, samples::Int)::OuterRouteFeatures
    if f.montecarlo_samples == samples && f.category == "montecarlo"
        return f
    end
    fields = NamedTuple{fieldnames(OuterRouteFeatures)}(
        ntuple(i -> getfield(f, i), fieldcount(OuterRouteFeatures))
    )
    # Force the montecarlo routing category: other categories' default-route
    # rules describe a single coupled simulation and can answer :process for a
    # shape whose candidate set is [:none, :threads]; the since-deleted
    # selector clamped that to a serial default on medium/large machines.
    return OuterRouteFeatures(; fields..., category="montecarlo", montecarlo_samples=samples)
end

# Set by a threaded dispatch, cleared by the collection it motivates (below).
# A process campaign that follows nothing threaded -- the first campaign of a
# session, a race's own batches, every point of the paper harness -- has a
# clean heap and pays nothing. Measured through the harness at B12
# independent_1sat_1hr (256 x 37 ms samples, 12 workers): the unconditional
# collection, multiplied by the five dispatches the since-deleted route race
# made, put R6 at 3.4x / 1.7x
# the static process route at t=1 / t=12 with identical per-sample times.
const _GC_DEBT = Base.Threads.Atomic{Bool}(false)

# SPACEAGORA_CAMPAIGN_DISPATCH_TRACE=1 prints where a campaign's wall went:
# route plan, pool readiness, the dispatch itself, feedback. Read once per
# campaign.
@inline function _dispatch_trace_enabled()::Bool
    return lowercase(strip(get(ENV, "SPACEAGORA_CAMPAIGN_DISPATCH_TRACE", "0"))) in ("1", "true", "yes", "on")
end

# SPACEAGORA_POOL_DISPATCH_PROBE=1 runs the fixed-cost attribution once per
# process, on the campaign's own closure and the pool's own workers, before a
# dispatch's timed region. See `_probe_pool_dispatch_cost`: a run that probes
# is not a run whose campaign times mean anything.
const _POOL_PROBE_DONE = Base.Threads.Atomic{Bool}(false)

@inline function _pool_probe_enabled()::Bool
    return lowercase(strip(get(ENV, "SPACEAGORA_POOL_DISPATCH_PROBE", "0"))) in ("1", "true", "yes", "on")
end

function _maybe_probe_pool_dispatch(f, seed, workers::Vector{Int}, local_slots::Int)::Nothing
    (_pool_probe_enabled() && !isempty(workers)) || return nothing
    Base.Threads.atomic_xchg!(_POOL_PROBE_DONE, true) && return nothing
    try
        _probe_pool_dispatch_cost(f, seed, workers; local_slots=local_slots)
    catch err
        @warn "Pool dispatch probe failed." exception=(err, catch_backtrace())
    end
    return nothing
end

# What the post-campaign collection on the workers is: `incremental` (the
# default, `GC.gc(false)`), `full` (`GC.gc()`, what this hook did before), or
# `off`. See `_collect_on_workers` for what the three cost.
@inline function _worker_gc_mode()::Symbol
    raw = lowercase(strip(get(ENV, "SPACEAGORA_POOL_WORKER_GC", "incremental")))
    raw in ("off", "0", "false", "no") && return :off
    raw in ("full", "major", "1", "true", "yes") && return :full
    return :incremental
end

# The collection a worker runs between campaigns is a YOUNG-generation one.
#
# A full one does not fit between two campaigns. Measured on this workstation
# at the P3 point (independent_1sat_1hr, 64 samples, 8 workers, 8 threads),
# with SPACEAGORA_POOL_DISPATCH_PROBE=1: a trivial round trip issued right
# after `remote_do(GC.gc, w)` reaches all eight workers waits 587-714 ms, and
# the next campaign starts well inside that window. The dispatch trace shows
# what that costs where it lands: every pool worker's FIRST sample occupied
# 299-407 ms while reporting 37-54 ms of work, against a 43.9 ms median for
# every later sample on the same workers. The same round trip after
# `GC.gc(false)` waits 7.8-12.7 ms, and with it the first sample occupies what
# it works. P3's median campaign goes from 0.661 s to 0.401 s.
#
# Collecting nothing is worse than either, and for the reason the hook was
# written: over five repeats with the hook off, two campaigns ran at 0.398 and
# 0.420 s and two at 0.692 and 0.806 s, and the trace caught the cause in one
# of them -- a single sample reporting 509 ms of work on a worker that had
# stopped to collect in the middle of the round. Median 0.692 s.
#
# `GC.gc(true)` and `GC.gc(false)` rather than a shipped closure: `remote_do`
# passes arguments, and `GC.gc` resolves on a bare worker.
function _collect_on_workers(workers::Vector{Int})::Nothing
    mode = _worker_gc_mode()
    mode === :off && return nothing
    full = mode === :full
    for w in workers
        Distributed.remote_do(GC.gc, w, full)
    end
    return nothing
end

# Per-consumer occupancy: each consumer's FIRST sample against the rest of its
# own samples.
#
# A dispatch's fixed cost is paid once per consumer, at its first take, so a
# campaign-wide mean cannot see it and the completion timeline can only show
# that the first round was slow, not what in it was. This splits the two: the
# work each first sample reported (timed where it ran) beside the occupancy
# the coordinator saw for it, and the median occupancy of everything after.
function _trace_consumer_occupancy(samples, classes, takes, ordinals, start_ns::UInt64)::Nothing
    (classes === nothing || takes === nothing || ordinals === nothing) && return nothing
    n = length(classes)
    finished = fill(NaN, n)
    work = fill(NaN, n)
    for s in samples
        (1 <= s.index <= n) || continue
        finished[s.index] = s.finished_ns
        work[s.index] = s.elapsed_s
    end
    started = Float64(start_ns)
    med(v::Vector{Float64}) = isempty(v) ? NaN : sort(v)[cld(length(v), 2)]
    ms(v) = round.(v .* 1.0e3; digits=1)
    for class in (:worker, :local)
        members = [i for i in 1:n if classes[i] === class && takes[i] > 0.0 && isfinite(finished[i])]
        isempty(members) && continue
        first_occupancy = Float64[]
        first_work = Float64[]
        first_take = Float64[]
        rest_occupancy = Float64[]
        for ordinal in sort!(unique(ordinals[i] for i in members))
            own = sort!([i for i in members if ordinals[i] == ordinal]; by = i -> takes[i])
            for (k, i) in enumerate(own)
                occupancy = (finished[i] - takes[i]) / 1.0e9
                if k == 1
                    push!(first_occupancy, occupancy)
                    push!(first_work, work[i])
                    push!(first_take, (takes[i] - started) / 1.0e9)
                else
                    push!(rest_occupancy, occupancy)
                end
            end
        end
        println("[dispatch-trace] $(class) first_take=$(ms(first_take))ms " *
                "first_occupancy=$(ms(first_occupancy))ms first_work=$(ms(first_work))ms " *
                "rest_median_occupancy=$(round(med(rest_occupancy) * 1.0e3; digits=1))ms " *
                "rest_n=$(length(rest_occupancy))")
    end
    return nothing
end

function _run_campaign_with_route_env(f, spec::MonteCarloSpec, plan;
                                      class_sink::Union{Nothing, Vector{Symbol}} = nothing,
                                      take_sink::Union{Nothing, Vector{Float64}} = nothing)
    # Collect BEFORE dispatch (V2). A threaded campaign leaves the coordinator
    # with a heap of many GiB, and the process route's dispatch loop -- a set
    # of async tasks each blocking on one remote call -- then stalls in the
    # coordinator's own full collections while every worker sits idle.
    # Measured through the production runner on montecarlo_heavy_aerobraking
    # at (12 threads, 12 workers): a process campaign that followed a threaded
    # campaign took 19.3 s against 7.5 s in steady state, and 0.86-1.08 s
    # against 0.44 s on independent_1sat_1hr. The route bandit recorded those
    # readings and drifted to threads. The benchmark harness has always
    # collected before each batch, which is why it never showed this; in
    # production it lands once, on the process campaign after the must-measure
    # threads exploration, and that is the one the bandit learns from.
    if hasproperty(plan, :gc_first) && plan.gc_first && plan.route === :process && _GC_DEBT[]
        GC.gc()
        _GC_DEBT[] = false
    end
    worker_count = min(spec.threads, length(spec.seeds))
    worker_count > 1 || return run_monte_carlo(f, spec)
    if plan.route === :process
        # Bypasses run_monte_carlo (which validates its thread count against
        # Threads.nthreads() -- not meaningful here, since process workers
        # aren't Julia threads) and dispatches straight to the process pool.
        pool = campaign_process_pool()
        t_ensure = time_ns()
        # warmup_fn reuses f itself (the exact closure about to be dispatched
        # for real) so a newly-added worker's large one-time JIT/specialization
        # cost (see ensure_process_workers!'s docstring) is paid here, once,
        # rather than silently inside this call's own timed dispatch below.
        # PROCESS_WARMUP lets a caller swap in a cheaper representative call,
        # or skip the warm-up, for campaigns whose samples are long.
        warm = PROCESS_WARMUP[]
        warmup_fn = warm === nothing ? (() -> f(first(spec.seeds))) : warm === false ? nothing : warm
        # The implicit warm-up repeats the same sample, which may own output
        # or checkpoint files. Only an explicit custom warm-up opts into overlap.
        worker_ids = ensure_process_workers!(pool, worker_count; warmup_fn=warmup_fn,
                                             warmup_concurrent=(warm !== nothing))
        active_workers = worker_ids[1:min(worker_count, length(worker_ids))]
        # Mixed dispatch: the coordinator's spare threads take samples from the
        # same queue as the workers. Their inner budget is their share of this
        # process's pool, declared once around the whole dispatch -- never per
        # task, since ENV is process-global and the tasks run concurrently.
        local_slots = hasproperty(plan, :local_slots) ? Int(plan.local_slots) : 0
        _maybe_probe_pool_dispatch(f, first(spec.seeds), active_workers, local_slots)
        trace = _dispatch_trace_enabled()
        # Consumer bookkeeping for the trace. The caller's sinks win when it
        # has its own; otherwise the trace allocates them, so
        # a traced run can attribute a dispatch's wall to individual consumers
        # rather than to the pool as a whole. Two array writes per sample, and
        # only when tracing.
        n_seeds = length(spec.seeds)
        classes = class_sink === nothing && trace ? fill(:unset, n_seeds) : class_sink
        takes = take_sink === nothing && trace ? zeros(Float64, n_seeds) : take_sink
        ordinals = trace ? zeros(Int, n_seeds) : nothing
        start_ns = time_ns()
        trace && println("[dispatch-trace] ensure_process_workers=$(round((start_ns - t_ensure) / 1e9; digits=3))s " *
            "workers=$(length(active_workers)) local_slots=$(local_slots) pool_size=$(length(worker_ids))")
        samples = if local_slots > 0
            withenv(outer_split_env_pairs(local_slots)...) do
                _run_monte_carlo_mixed(f, spec.seeds, spec, active_workers, local_slots;
                                       class_sink=classes, take_sink=takes,
                                       ordinal_sink=ordinals,
                                       cache_pool=pool)
            end
        else
            _run_monte_carlo_process(f, spec.seeds, spec, active_workers; class_sink=classes,
                                     take_sink=takes, ordinal_sink=ordinals,
                                     cache_pool=pool)
        end
        elapsed_s = (time_ns() - start_ns) / 1.0e9
        if trace
            fin = sort!(Float64[x.finished_ns for x in samples if isfinite(x.finished_ns)])
            rel = isempty(fin) ? Float64[] : round.((fin .- start_ns) ./ 1e9; digits=2)
            println("[dispatch-trace] process dispatch=$(round(elapsed_s; digits=3))s n=$(length(samples)) " *
                "worker_elapsed_sum=$(round(sum(x.elapsed_s for x in samples); digits=2))s completions_s=$(rel)")
            _trace_consumer_occupancy(samples, classes, takes, ordinals, start_ns)
        end
        # Collect on the workers NOW, while they sit idle between campaigns,
        # rather than letting each one collect mid-round in the next campaign
        # and stall the whole round on the straggler. Measured on
        # independent_1sat_1hr, 64 samples over 12 workers (~950 MB allocated
        # per campaign across the pool): a campaign is 0.27 s except when a
        # worker's collection lands inside it -- 0.38 s, 0.57 s, with 0.4-1.7 s
        # of GC summed across the workers against 0.1 s -- and that lands on
        # every second or third campaign. The noise it put on the route
        # bandit's observations is what made the tie decision unreliable here.
        #
        # Fire-and-forget, which is only sound if the collection ENDS before
        # the next campaign starts. A full one does not: it moved the stall
        # from the middle of a round to the front of the next one, where it is
        # still in the way, and that is what the next campaign's first round
        # was waiting for. `_collect_on_workers` carries the measurement and
        # the young-generation collection that fits.
        _collect_on_workers(active_workers)
        # The local slots ran samples on the coordinator's own heap, exactly
        # as a threaded dispatch does, and leave the same debt behind.
        local_slots > 0 && (_GC_DEBT[] = true)
        spec.fail_fast && _throw_first_monte_carlo_failure(samples)
        return MonteCarloResult(samples, elapsed_s, length(active_workers) + local_slots;
                                route=:process, local_slots=local_slots)
    end
    env_pairs = Pair{String, String}["SPACEAGORA_OUTER_PARALLEL_ACTIVE" => "1"]
    # Split the thread pool between the outer workers and each sample's inner
    # parallelism instead of oversubscribing. An inherited budget is a ceiling
    # this split may lower, never one that outranks it: whoever set it did not
    # know how many samples would run beside each other. See
    # `capped_inner_thread_budget`.
    declared = capped_inner_thread_budget(plan.inner_thread_budget)
    declared === nothing ||
        push!(env_pairs, "SPACEAGORA_INNER_THREAD_BUDGET" => string(declared))
    # The budget each sample will actually resolve, traced beside the width.
    # A campaign that overstates it looks healthy in every other column --
    # same route, same width, same plan -- so without this the only symptom
    # is the wall time. See `capped_inner_thread_budget`.
    _dispatch_trace_enabled() && println(
        "[dispatch-trace] threads dispatch workers=$(worker_count) " *
        "plan_budget=$(plan.inner_thread_budget) declared=$(declared === nothing ? "inherited" : string(declared)) " *
        "env_budget=$(get(ENV, "SPACEAGORA_INNER_THREAD_BUDGET", "<unset>"))")
    result = withenv(env_pairs...) do
        run_monte_carlo(f, spec)
    end
    worker_count > 1 && (_GC_DEBT[] = true)
    return result
end

function _run_campaign_adaptive(
    f,
    seeds;
    fail_fast::Bool,
    features::OuterRouteFeatures,
    tuning::OuterRouteTuning
)::MonteCarloResult
    seed_values = collect(seeds)
    isempty(seed_values) && return MonteCarloResult(MonteCarloSampleResult[], 0.0, 0)
    # Nested under an enclosing outer split the campaign runs its samples
    # serially: a nested split oversubscribes the machine, which is a property
    # of the situation and not of the planner.
    if ParallelPolicy.outer_parallel_active()
        return run_monte_carlo(f, MonteCarloSpec(seeds=seed_values, threads=1, fail_fast=fail_fast))
    end
    return _run_campaign_earned(
        f, seed_values,
        _campaign_features_for_routing(features, length(seed_values)),
        tuning; fail_fast=fail_fast)
end

function _run_monte_carlo_adaptive(
    f,
    seeds;
    fail_fast::Bool,
    route_features::Union{Nothing, OuterRouteFeatures},
    route_tuning::Union{Nothing, OuterRouteTuning}
)::MonteCarloResult
    features = route_features === nothing ? campaign_route_features(samples=0) : route_features
    tuning = route_tuning === nothing ? _campaign_route_tuning() : route_tuning
    return _run_campaign_adaptive(f, seeds; fail_fast=fail_fast, features=features, tuning=tuning)
end
