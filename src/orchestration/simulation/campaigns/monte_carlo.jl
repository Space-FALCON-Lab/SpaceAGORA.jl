using ..SimulationModel.SimConfig: _with_fields

"""
    MonteCarloSpec(; seeds, threads=1, fail_fast=false)

Configuration for [`run_monte_carlo`](@ref).

`seeds` is any finite iterable of per-sample identifiers. `threads` caps the
number of Monte Carlo worker tasks used by the runner; Julia must already have
been started with at least that many threads, for example
`julia --threads=8 --project=. script.jl`. `fail_fast=true` rethrows the first
sample failure after already-running threaded work reaches a scheduling point.
"""
struct MonteCarloSpec{S}
    seeds::S
    threads::Int
    fail_fast::Bool
end

function MonteCarloSpec(; seeds, threads::Integer=1, fail_fast::Bool=false)
    threads > 0 || throw(ArgumentError("MonteCarloSpec.threads must be > 0; got $(threads)."))
    return MonteCarloSpec(seeds, Int(threads), fail_fast)
end

"""
    MonteCarloSampleResult

Result for one Monte Carlo sample.

Fields include `index`, `seed`, `success`, `elapsed_s`, `value`, `error`, and
`backtrace`. Successful samples store the user function's return value in
`value`; failed samples store the thrown exception and captured stack trace.
"""
Base.@kwdef struct MonteCarloSampleResult
    index::Int
    seed::Any
    success::Bool
    elapsed_s::Float64
    # Seconds of `elapsed_s` spent in garbage collection (process-wide, so it
    # includes concurrent samples' collections). Logged only; no decision reads it.
    gc_s::Float64 = NaN
    value::Any = nothing
    error::Any = nothing
    backtrace::Any = nothing
    # Coordinator clock (`time_ns`) at which this sample's result was in hand,
    # stamped by the dispatcher that collected it (`_stamp_finished`). NaN when
    # the sample was constructed elsewhere and never collected -- on a process
    # worker, before the round trip home. The route bandit reads the spread of
    # these to credit a route with its steady per-sample cost rather than the
    # campaign's mean (see `steady_per_sample_s`).
    finished_ns::Float64 = NaN
end

@inline function _stamp_finished(s::MonteCarloSampleResult)::MonteCarloSampleResult
    return _with_fields(s; finished_ns=Float64(time_ns()))
end

"""
    MonteCarloResult

Aggregate result returned by [`run_monte_carlo`](@ref).

`samples` preserves seed order for all samples that ran. `successful` and
`failed` are convenience subsets of `samples`. `elapsed_s` is the total campaign
wall time, and `threads` is the number of samples the run kept in flight at
once. `route` is the outer route that ran them (`:none`, `:threads` or
`:process`), and `local_slots` how many of those in-flight samples the
coordinator ran on its own threads beside the process pool (mixed dispatch;
zero for every other route).
"""
struct MonteCarloResult
    samples::Vector{MonteCarloSampleResult}
    successful::Vector{MonteCarloSampleResult}
    failed::Vector{MonteCarloSampleResult}
    elapsed_s::Float64
    threads::Int
    route::Symbol
    local_slots::Int
end

function MonteCarloResult(samples::Vector{MonteCarloSampleResult}, elapsed_s::Real, threads::Integer;
                          route::Symbol = (threads > 1 ? :threads : :none), local_slots::Integer = 0)
    successful = MonteCarloSampleResult[s for s in samples if s.success]
    failed = MonteCarloSampleResult[s for s in samples if !s.success]
    return MonteCarloResult(samples, successful, failed, Float64(elapsed_s), Int(threads), route, Int(local_slots))
end

"""
    steady_per_sample_s(result::MonteCarloResult) -> Float64

The campaign's per-sample cost once it was running steadily: the wall between
the median completion and the last one, divided by the samples that completed
in that window. Falls back to `elapsed_s / n` when fewer than four samples
carry a completion stamp.

`elapsed_s / n` is what a campaign cost; this is what the next one will. The
difference is everything the first campaign of a route pays once -- the
process pool spinning up, a worker JIT-compiling the sample closure, the
coordinator compiling the dispatcher -- and it is not small: measured on the
TRX50's L12 (independent_1sat_1hr, 64 samples, 24 workers) the process route's
first campaign took 3.16 s against 0.20 s at steady state. Credited with the
mean, the route bandit rated the pool at 49 ms per sample against the threads
route's 16 ms, chose threads, and had no reason ever to re-try the pool it had
mis-measured; the static process route ran the same shape 3x faster.
"""
function steady_per_sample_s(result::MonteCarloResult)::Float64
    n = length(result.samples)
    n <= 0 && return 0.0
    mean_s = result.elapsed_s / n
    stamps = Float64[s.finished_ns for s in result.samples if isfinite(s.finished_ns)]
    length(stamps) >= 4 || return mean_s
    sort!(stamps)
    half = length(stamps) ÷ 2
    span_s = (stamps[end] - stamps[half]) / 1.0e9
    tail = length(stamps) - half
    (isfinite(span_s) && span_s > 0.0 && tail > 0) || return mean_s
    return span_s / tail
end

"""
    _warm_campaign_dispatchers()

Run every Monte Carlo dispatcher once on a trivial sample: the serial loop, the
mixed dispatcher on local slots, and -- given a second thread -- the threaded
dispatcher and the mixed dispatcher at width two, then the steady-cost
estimator over the result. This is the body of the package's precompile
workload (see `@compile_workload` in `SpaceAGORA.jl`), kept as a function so
it is one piece of code compiled into the pkgimage at precompile time and
exercised by the test suite at run time; a `@compile_workload` block's own
lines never execute in a test process.
"""
function _warm_campaign_dispatchers()::Nothing
    sample = seed -> seed * 2
    seeds = collect(1:4)
    spec1 = MonteCarloSpec(seeds = seeds, threads = 1)
    serial = _run_monte_carlo_serial(sample, seeds, spec1)
    _run_monte_carlo_mixed(sample, seeds, spec1, Int[], 1)
    if Base.Threads.nthreads() > 1
        spec2 = MonteCarloSpec(seeds = seeds, threads = 2)
        _run_monte_carlo_threaded(sample, seeds, spec2, 2)
        _run_monte_carlo_mixed(sample, seeds, spec2, Int[], 2)
    end
    steady_per_sample_s(MonteCarloResult(serial, 0.01, 1))
    return nothing
end

function _validate_monte_carlo_threads(threads::Int)
    available = Base.Threads.nthreads()
    if threads > available
        throw(ArgumentError(
            "Monte Carlo requested threads=$(threads), but Julia was started with only $(available) thread(s). " *
            "Restart Julia with `--threads=$(threads)` or request fewer Monte Carlo threads."
        ))
    end
    return threads
end

function _run_monte_carlo_sample(f, index::Int, seed)
    start_ns = time_ns()
    gc_ns = Base.gc_time_ns()
    try
        value = f(seed)
        elapsed_s = (time_ns() - start_ns) / 1.0e9
        return MonteCarloSampleResult(
            index=index,
            seed=seed,
            success=true,
            elapsed_s=elapsed_s,
            gc_s=(Base.gc_time_ns() - gc_ns) / 1.0e9,
            value=value
        )
    catch err
        bt = stacktrace(catch_backtrace())
        elapsed_s = (time_ns() - start_ns) / 1.0e9
        return MonteCarloSampleResult(
            index=index,
            seed=seed,
            success=false,
            elapsed_s=elapsed_s,
            gc_s=(Base.gc_time_ns() - gc_ns) / 1.0e9,
            error=err,
            backtrace=bt
        )
    end
end

function _throw_first_monte_carlo_failure(samples::Vector{MonteCarloSampleResult})
    idx = findfirst(s -> !s.success, samples)
    idx === nothing && return nothing
    sample = samples[idx]
    throw(ErrorException("Monte Carlo sample $(sample.index) with seed $(sample.seed) failed: $(sample.error)"))
end

function _run_monte_carlo_serial(f, seeds::Vector, spec::MonteCarloSpec)
    samples = MonteCarloSampleResult[]
    for (index, seed) in enumerate(seeds)
        sample = _stamp_finished(_run_monte_carlo_sample(f, index, seed))
        push!(samples, sample)
        if spec.fail_fast && !sample.success
            _throw_first_monte_carlo_failure(samples)
        end
    end
    return samples
end

function _run_monte_carlo_threaded(f, seeds::Vector, spec::MonteCarloSpec, worker_count::Int)
    jobs = Channel{Tuple{Int, Any}}(length(seeds))
    for (index, seed) in enumerate(seeds)
        put!(jobs, (index, seed))
    end
    close(jobs)

    samples = Vector{Union{Nothing, MonteCarloSampleResult}}(nothing, length(seeds))
    stop_requested = Base.Threads.Atomic{Bool}(false)

    Base.@sync begin
        for _ in 1:worker_count
            Base.Threads.@spawn begin
                for (index, seed) in jobs
                    spec.fail_fast && stop_requested[] && break
                    sample = _stamp_finished(_run_monte_carlo_sample(f, index, seed))
                    samples[index] = sample
                    if spec.fail_fast && !sample.success
                        Base.Threads.atomic_xchg!(stop_requested, true)
                        break
                    end
                end
            end
        end
    end

    # samples[index] writes plus the in-order filter above already leave
    # `completed` sorted by index; no re-sort needed.
    completed = MonteCarloSampleResult[s for s in samples if s !== nothing]
    if spec.fail_fast
        _throw_first_monte_carlo_failure(completed)
    end
    return completed
end

# Process-backend counterpart of `_run_monte_carlo_threaded`: identical
# job-queue structure, but each sample runs via `remotecall_fetch` on one of
# `worker_ids` instead of a local `Threads.@spawn` task. The remote callable is
# a closure over `f` dispatched through a `CachingPool`, so the (potentially
# large, configuration-capturing) closure is serialized to each worker once and
# referenced by identity afterwards, instead of being re-serialized with every
# sample. The dispatch loop itself uses `@async`/`@sync` (not `Threads.@spawn`):
# each task just blocks on IPC waiting for a worker's reply, so it should not
# occupy an OS thread the way genuinely CPU-bound work would.
"""
    _make_dispatch_runner(f)

The per-sample callable a consumer runs: `f` wrapped in the result and timing
bookkeeping every route shares. This is the object a `CachingPool` keys its
worker-side cache on, so it is built once per dispatch.
"""
_make_dispatch_runner(f) = (index, seed) -> _run_monte_carlo_sample(f, index, seed)

# A remote call runs on the worker's first thread. On a multi-threaded worker
# each sample is spawned so that concurrent samples occupy the other threads, and
# told its share of them: the worker's threads over the `running` samples it holds
# at once. The coordinator's split does not reach another process, so the share is
# worked out on the worker, when the sample runs.
_spawn_on_worker(run_sample, running::Int) = (index, seed) -> with_outer_split_share(split_share(running)) do
    fetch(Base.Threads.@spawn run_sample(index, seed))
end

# The most samples one worker runs at once. The worker pool hands out its slots in
# turn over the workers, so fewer samples than slots are spread evenly over them.
_samples_per_worker(samples::Int, workers::Int, slots::Int)::Int = clamp(cld(samples, max(1, workers)), 1, slots)

"""
    _run_monte_carlo_mixed(f, seeds, spec, worker_ids, local_slots;
                           slots_per_worker=1, class_sink=nothing, take_sink=nothing,
                           ordinal_sink=nothing, worker_runner=nothing) -> Vector{MonteCarloSampleResult}

One job queue, two kinds of consumer: one `@async` feeder per pool worker,
each blocking on a `remotecall_fetch` of a single sample, and `local_slots`
`Threads.@spawn` tasks running samples in this process. Whichever finishes a
sample first takes the next, so a slow slot (a 1-thread worker on a heavy
sample) is balanced against a fast one without any static partition.

`class_sink`, when given, is a `Vector{Symbol}` as long as `seeds` into which
each sample's consumer class (`:worker` or `:local`) is written at its own
index, the same way `samples[index]` is. Nothing in the result itself records
which kind of consumer ran a sample -- a worker's `elapsed_s` is measured on
the worker and comes home indistinguishable from a local slot's -- and a
trace needs that split to attribute a dispatch's wall to the two classes.

`take_sink` is the companion: the coordinator's `time_ns()` at the moment that
consumer TOOK the job, written at the same index. With `finished_ns` (stamped
when its result was in hand) it brackets one consumer's occupancy for one
sample -- the work plus that sample's own share of the round trip and
serialization, and nothing else. Measured from a single dispatch-wide start
instead, the number carries the pool's shared setup and the queueing of
whoever was served earlier, which on an 8-worker round reads 965 ms for a
38 ms sample and is not a per-sample cost at all.

`ordinal_sink` is the third of that family: which consumer of its class ran
the sample, at the same index. With `class_sink` it identifies the individual
consumer, which is what separates "a pool worker's first sample is slow" from
"the pool is slow".

`worker_runner` replaces `remotecall_fetch` for the worker class. It exists so
the consumer bookkeeping above -- class tags and take stamps -- can be tested against both classes in one process, without
a `Distributed` pool. It changes nothing when `nothing`.

`slots_per_worker` is how many samples each pool worker runs at once: the
pool's `threads_per_worker`. Above 1 there are that many feeders per worker,
the `CachingPool` holds each worker id that many times (it hands a worker out
once per entry), and each sample is spawned onto its own worker thread.

Pool workers are `--threads=1` by default, so with W workers on a T-thread coordinator a
process-only campaign uses W cores and leaves T idle; the local slots are how
the process route fills them (see `ParallelProfiles.mixed_local_slots` for
how many). The caller sets the local samples' inner budget with
`with_outer_split_share(split_share(local_slots), ...)` around this call; a worker's samples
share its own threads (`_spawn_on_worker`). `local_slots = 0` is the process-only dispatch.
"""
function _run_monte_carlo_mixed(
    f, seeds::Vector, spec::MonteCarloSpec, worker_ids::Vector{Int}, local_slots::Int;
    slots_per_worker::Int = 1,
    class_sink::Union{Nothing, Vector{Symbol}} = nothing,
    take_sink::Union{Nothing, Vector{Float64}} = nothing,
    ordinal_sink::Union{Nothing, Vector{Int}} = nothing,
    worker_runner = nothing
)
    (isempty(worker_ids) && local_slots < 1) && throw(ArgumentError(
        "_run_monte_carlo_mixed needs at least one pool worker or one local slot."))
    class_sink === nothing || length(class_sink) == length(seeds) || throw(ArgumentError(
        "_run_monte_carlo_mixed class_sink must have one entry per seed; got " *
        "$(length(class_sink)) for $(length(seeds)) seeds."))
    take_sink === nothing || length(take_sink) == length(seeds) || throw(ArgumentError(
        "_run_monte_carlo_mixed take_sink must have one entry per seed; got " *
        "$(length(take_sink)) for $(length(seeds)) seeds."))
    ordinal_sink === nothing || length(ordinal_sink) == length(seeds) || throw(ArgumentError(
        "_run_monte_carlo_mixed ordinal_sink must have one entry per seed; got " *
        "$(length(ordinal_sink)) for $(length(seeds)) seeds."))
    jobs = Channel{Tuple{Int, Any}}(length(seeds))
    for (index, seed) in enumerate(seeds)
        put!(jobs, (index, seed))
    end
    close(jobs)

    samples = Vector{Union{Nothing, MonteCarloSampleResult}}(nothing, length(seeds))
    stop_requested = Base.Threads.Atomic{Bool}(false)
    # Both classes run the same callable; only how it is reached differs.
    run_sample = _make_dispatch_runner(f)
    remote_sample = slots_per_worker > 1 ?
        _spawn_on_worker(run_sample, _samples_per_worker(length(seeds), length(worker_ids), slots_per_worker)) : run_sample
    pool = worker_runner === nothing && !isempty(worker_ids) ?
        CachingPool(repeat(worker_ids, slots_per_worker)) : nothing
    if pool !== nothing && (err = _runner_unreadable(worker_ids, remote_sample)) !== nothing
        throw(err)
    end
    consume = (run, class, ordinal) -> begin
        while true
            spec.fail_fast && stop_requested[] && break
            # The channel is filled and closed before any consumer starts, so
            # `take!` either returns a job or throws because the queue is
            # drained. That is what ends the loop; there is no other producer.
            job = try
                take!(jobs)
            catch
                break
            end
            index, seed = job
            take_sink === nothing || (take_sink[index] = Float64(time_ns()))
            sample = _stamp_finished(run(index, seed))
            samples[index] = sample
            class_sink === nothing || (class_sink[index] = class)
            ordinal_sink === nothing || (ordinal_sink[index] = ordinal)
            if spec.fail_fast && !sample.success
                Base.Threads.atomic_xchg!(stop_requested, true)
                break
            end
        end
    end

    try
        Base.@sync begin
            for (ordinal, _) in enumerate(worker_ids), _ in 1:slots_per_worker
                run = worker_runner === nothing ?
                    ((index, seed) -> remotecall_fetch(remote_sample, pool, index, seed)) :
                    ((index, seed) -> worker_runner(f, index, seed))
                Base.@async consume(run, :worker, ordinal)
            end
            for ordinal in 1:local_slots
                Base.Threads.@spawn consume(run_sample, :local, ordinal)
            end
        end
    finally
        # Drop the cached closure on the workers; it can capture large
        # configuration state that should not outlive the campaign.
        pool === nothing || Distributed.clear!(pool)
    end

    # samples[index] writes plus the in-order filter above already leave
    # `completed` sorted by index; no re-sort needed.
    completed = MonteCarloSampleResult[s for s in samples if s !== nothing]
    if spec.fail_fast
        _throw_first_monte_carlo_failure(completed)
    end
    return completed
end

_runner_arrives(_) = true

# The first error a worker raises on receiving `runner`, or `nothing`. Dispatch
# checks this before any feeder calls a worker through a `CachingPool`: a worker
# that cannot read the runner (a type only the coordinator defines) fails the
# first call, which never fills the pool's cache entry, and every other call to
# that worker waits on the entry forever.
function _runner_unreadable(workers::Vector{Int}, runner)
    try
        asyncmap(w -> remotecall_fetch(_runner_arrives, w, runner), workers)
        return nothing
    catch err
        return err
    end
end

# Process-backend dispatch: the mixed dispatcher with no local slots.
function _run_monte_carlo_process(f, seeds::Vector, spec::MonteCarloSpec, worker_ids::Vector{Int};
                                  slots_per_worker::Int = 1,
                                  class_sink::Union{Nothing, Vector{Symbol}} = nothing,
                                  take_sink::Union{Nothing, Vector{Float64}} = nothing,
                                  ordinal_sink::Union{Nothing, Vector{Int}} = nothing)
    return _run_monte_carlo_mixed(f, seeds, spec, worker_ids, 0; slots_per_worker = slots_per_worker,
                                  class_sink = class_sink,
                                  take_sink = take_sink, ordinal_sink = ordinal_sink)
end

"""
    with_outer_split_share(f, share)

Run `f` as the samples of a threaded outer split: the split is declared active,
and each sample's inner thread budget is at most `share`, its slice of the
thread pool (callers pass `fld(Threads.nthreads(), workers)`).

Without the budget a sample resolves `effective_inner_thread_budget()` to the
whole pool. The V2 static width rule takes
`min(items, budget)` and holds it, so every concurrent sample threads its
callbacks at full pool width. Measured on B15 mcgrid_16sat_8mc at 12 threads,
8 concurrent samples: 10.33 s per sample with the pool advertised, 3.07 s with
the share advertised.

An inherited budget is a CEILING the split may lower, not one it must honor
(see `capped_inner_thread_budget`). It used to outrank the share outright, and
that is the wrong way round whenever the inherited value is the wider of the
two. Whoever set it did not know how many samples would run beside each other;
this is the only place that does. Honoring a whole-pool budget under a W-wide
split hands every one of W concurrent samples the whole pool, and nothing
downstream can detect it: the width and the route are both still correct, so
the campaign looks healthy from the outside.

Measured on this repo's 24-logical-core workstation, mcgrid_8sat_16mc at
32 threads, 16 samples over a warm store, R6, idle box: 1.57 s per campaign
and 43.9 GB summed sample allocation with the share declared, against 2.50 s
and 69.9 GB with an inherited `SPACEAGORA_INNER_THREAD_BUDGET=32` honored --
1.59x on both. `policy_threads_enabled_total` separates the two regimes
cleanly (0 against 874), which is what makes the overstatement identifiable
in a row after the fact.

A narrower explicit budget still wins, since it can only reduce concurrency.
The split is scoped to the samples `f` spawns, not written to the process
environment, so a concurrent run never sees it.
"""
function with_outer_split_share(f, share::Int)
    return ParallelProfiles.with_outer_split(f, capped_inner_thread_budget(share))
end

# A split of `worker_count` concurrent samples gives each an equal slice of the pool.
split_share(worker_count::Int)::Int = max(1, fld(Base.Threads.nthreads(), max(1, worker_count)))

"""
    capped_inner_thread_budget(share) -> Union{Nothing, Int}

The per-sample inner thread budget an outer split of this `share` must
declare, or `nothing` when the environment already says something the split
is happy with.

`nothing` means "leave `SPACEAGORA_INNER_THREAD_BUDGET` alone": either the
inherited value is already at or below `share`, or it is unparseable, in
which case the split declines to rewrite a setting it cannot read rather than
silently discarding it. Anything else is the value to declare -- `share` when
nothing was inherited, and `share` again when the inherited budget is wider
than the split can afford. See `with_outer_split_share` for why a wider
inherited budget does not win.
"""
function capped_inner_thread_budget(share::Int)::Union{Nothing, Int}
    floor_share = max(1, share)
    enclosing = ParallelProfiles.outer_split()
    raw = if enclosing !== nothing && enclosing.inner_thread_budget !== nothing
        string(enclosing.inner_thread_budget)
    else
        strip(get(ENV, "SPACEAGORA_INNER_THREAD_BUDGET", ""))
    end
    isempty(raw) && return floor_share
    inherited = tryparse(Int, raw)
    inherited === nothing && return nothing
    # A non-positive inherited budget is how the policy layer spells "the whole
    # pool" (effective_inner_thread_budget), so it is the widest value there is
    # and the split must cap it.
    inherited <= 0 && return floor_share
    return inherited > floor_share ? floor_share : nothing
end

"""
    run_monte_carlo(f, seeds; fail_fast=false) -> MonteCarloResult
    run_monte_carlo(f, spec::MonteCarloSpec) -> MonteCarloResult

Run `f(seed)` for each Monte Carlo seed and return ordered sample results.

SpaceAGORA chooses how to run the campaign: it starts on threads, one sample
per thread, and starts the process pool only when the rate of that first wave
shows the remaining work would earn the pool's startup. A single sample, or a
single thread with no worthwhile pool, runs serially. Start Julia with threads
(`julia --threads=auto`):

```julia
result = run_monte_carlo(1:100) do seed
    sol = run_simulation(make_config_for_seed(seed); return_solution=true)
    (seed=seed, retcode=sol.retcode, final_state=sol.u[end])
end
```

The result holds every sample's return value until the campaign ends, so return
only the fields you need. A sample that returns the whole `run_simulation` result
keeps that sample's solution history in memory. If you need only the end state,
pass `save_trajectory=false` (see `run_simulation`) so the solver keeps just the
first and last state; without `return_solution=true` no solution is returned.

The `parallel` and `threads` keywords were removed. They are still accepted: they
are ignored, with a one-time warning. `MonteCarloSpec` fixes the worker count
explicitly and bypasses the choice.

The runner records per-sample exceptions instead of throwing by default, so a
long campaign can finish and report all failures. Set `fail_fast=true` to throw
on the first failed sample.

While more than one threaded worker is active the runner declares an outer
split and an inner thread budget of at most `nthreads() ÷ workers` to its
samples, so inner and outer parallelism split the thread pool instead of
oversubscribing it. A campaign started inside another
campaign's worker yields to the enclosing split and runs serially.

`route_features` and `route_tuning` drive the internal routing machinery
the benchmark harness measures (`SpaceAGORA.ParallelProfiles`); they are not
needed to parallelize a campaign.
"""
function run_monte_carlo(f, spec::MonteCarloSpec)
    seeds = collect(spec.seeds)
    isempty(seeds) && return MonteCarloResult(MonteCarloSampleResult[], 0.0, 0)

    requested_threads = _validate_monte_carlo_threads(spec.threads)
    worker_count = min(requested_threads, length(seeds))

    start_ns = time_ns()
    samples = if worker_count == 1
        _run_monte_carlo_serial(f, seeds, spec)
    else
        # Every sample that runs beside others must be told its share of the
        # pool. See with_outer_split_share: without this each of the concurrent
        # solves believes it owns every thread, and under the V2 static width
        # rule that belief is acted on for the whole solve.
        with_outer_split_share(split_share(worker_count)) do
            _run_monte_carlo_threaded(f, seeds, spec, worker_count)
        end
    end
    elapsed_s = (time_ns() - start_ns) / 1.0e9
    return _warn_failed_samples(MonteCarloResult(samples, elapsed_s, worker_count))
end

# Failures are recorded rather than thrown, so a caller that never reads `failed`
# would otherwise take a short campaign for a complete one.
function _warn_failed_samples(result::MonteCarloResult)
    isempty(result.failed) && return result
    @warn "$(length(result.failed)) of $(length(result.samples)) Monte Carlo samples failed; " *
          "see `result.failed`. First failure, sample $(result.failed[1].index): $(result.failed[1].error)"
    return result
end

function run_monte_carlo(
    f,
    seeds;
    fail_fast::Bool=false,
    route_features::Union{Nothing, OuterRouteFeatures}=nothing,
    route_tuning::Union{Nothing, OuterRouteTuning}=nothing,
    parallel=nothing,
    threads=nothing
)
    warn_removed_campaign_keywords("run_monte_carlo", parallel, threads)
    SimulationEngine._note_single_thread_once()
    ParallelProfiles.warn_removed_env_once()
    tuning = _monte_carlo_tuning(route_features, route_tuning)
    features = route_features === nothing ? campaign_route_features(samples=0) : route_features
    tuning === nothing && (tuning = _campaign_route_tuning())
    return _warn_failed_samples(_run_campaign_adaptive(f, seeds; fail_fast=fail_fast, features=features, tuning=tuning))
end

"""
    _monte_carlo_tuning(route_features, route_tuning) -> Union{Nothing, OuterRouteTuning}

The route tuning `run_monte_carlo` plans with. Without
`route_features` the planner knows nothing about the sample function: not its
density model (so the native-GRAM routing guards cannot apply), not its
spacecraft count (so the memory cap cannot charge it), and not whether it can
run in a worker process at all. A sample function defined in a script's `Main`,
helpers and state it reaches there, and SPICE kernels the script furnished
exist only in this process, and a process-route sample that needs them fails.
So without features the process route is withheld (the tuning's
`process_max_workers` is 1) and the planner chooses among the in-process
routes; a caller that describes the workload with `route_features` (and has
prepared the workers) gets the process route back as a candidate.
"""
function _monte_carlo_tuning(route_features::Union{Nothing, OuterRouteFeatures},
                                  route_tuning::Union{Nothing, OuterRouteTuning})::Union{Nothing, OuterRouteTuning}
    route_features === nothing || return route_tuning
    base = route_tuning === nothing ? _campaign_route_tuning() : route_tuning
    fields = NamedTuple{fieldnames(OuterRouteTuning)}(
        ntuple(i -> getfield(base, i), fieldcount(OuterRouteTuning))
    )
    return OuterRouteTuning(; fields..., process_max_workers=1)
end

"""
    warn_removed_campaign_keywords(caller, parallel, threads)

Campaign entry points used to take `parallel=` and `threads=`. They are ignored
now that the policy chooses the route; say so once instead of failing the call.
"""
function warn_removed_campaign_keywords(caller::AbstractString, parallel, threads)
    parallel === nothing || ParallelProfiles.warn_removed_setting_once(
        "$(caller)(parallel=)", "parallel execution is the default and the policy chooses the route.")
    threads === nothing || ParallelProfiles.warn_removed_setting_once(
        "$(caller)(threads=)", "the policy chooses the worker count. A fixed count is only available " *
        "through MonteCarloSpec(threads=).")
    return nothing
end
