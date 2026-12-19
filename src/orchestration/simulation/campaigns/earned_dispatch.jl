# Campaign allocation: threads first, the process pool only once it has
# earned its startup.
#
# Independent samples start on this process's threads, one sample per thread.
# When the first wave has finished, its rate gives the time the rest would take
# on threads. Once the threaded time paid since the pool last started (earlier
# campaigns, this one so far, and its queued samples at that rate) reaches what
# the pool costs to start, the pool starts in the background while the threads
# keep working; once it is ready its workers join the same queue and the
# coordinator parks the threads they displace. A pool starts only if samples
# will still be queued when it is ready, so no worker starts that cannot take
# part in the campaign that started it. Campaigns too short to earn a pool on
# their own add their time to the next one's rent. After as many worker samples
# as workers have finished, the mixed allocation's rate over one more round is
# compared with the threads-only rate, and the pool is withdrawn if it is slower.
#
# No Julia process runs more than `_MAX_SAMPLES_PER_PROCESS` samples at once
# when the process route is preferred. The pool the router sizes is single-thread
# workers, one per core beside the coordinator, and becomes a hybrid of
# multi-thread workers only when memory limits the number of processes (see
# `_campaign_layout`). When the route rule prefers
# processes and the pool is cold, the pool starts at once beside the
# coordinator's samples, since waiting for a first sample only delays it (a
# first sample took 35-40 s on trx50 and the start another 66 s), provided it
# can join: the queue is longer than its start, at an assumed rate of one
# sample per startup per thread.
#
# Why measure rather than rule: Plan A measured the pool 1.2x to 12x faster
# than threads on every campaign row (warm pool), and the 12-thread workstation
# measured it 1.4x to 2.9x slower on analytic-density campaigns. A cold start
# costs 9-13 s before the first worker is ready on trx50 (W = 1..30), which a
# short campaign never earns back. So short campaigns never pay for a pool, and
# long ones keep it only where it is faster on their own samples.

# ponytail: one startup price per process, measured on the last start;
# per-workload prices if the first start's default misprices real campaigns.
const _POOL_STARTUP_DEFAULT_S = 15.0
const _POOL_STARTUP_S = Base.Threads.Atomic{Float64}(NaN)  # written by the join task, read by every campaign
const _POOL_KEEP_MARGIN = 1.1

# Threaded seconds that campaigns able to use the pool have spent since the
# pool last started: the rent toward the next start (see `_pool_earned`). An
# Atomic, not the dispatch lock, because it outlives any one campaign's
# dispatch state and is read and written from campaign code on different
# threads; the lock is per campaign.
# ponytail: a racing add can be lost; per-campaign accounting if concurrent
# top-level campaigns become common.
const _POOL_RENT_S = Base.Threads.Atomic{Float64}(0.0)

# Rent or buy: start the pool once the threaded time paid toward it reaches
# what a start costs. Against the best plan in hindsight this pays at most
# twice, whatever the pool's speed turns out to be; with a known speed a
# higher threshold can do better, but the speed is measured only after the
# pool joins. Record: JAIS-2026-SpaceAGORA data/raw/theory_routing_20261213/ski_rental.
_pool_earned(rent_s::Float64, startup_s::Float64)::Bool = rent_s >= startup_s

# Rent paid and still queued: earlier campaigns, this one so far, and this
# one's queued samples at the threads' rate.
_pool_rent(elapsed_s::Float64, remaining::Int, rate::Float64)::Float64 =
    _POOL_RENT_S[] + elapsed_s + remaining / rate

# A pool the caller sized is used as it is, even at one worker, and so is one
# hybrid worker of several threads; otherwise one single-thread worker is no
# better than a thread.
_min_pool_workers(pool::ProcessPool, slots::Int)::Int = (pool.caller_sized || slots > 1) ? 1 : 2

# Concurrent samples the coordinator runs on process-preferred workloads, the
# only ones it is measured on. Measured on trx50 (64 cores, one socket;
# Mars Monte Carlo, 128 samples of 8 spacecraft with native GRAM point density,
# record: JAIS-2026-SpaceAGORA data/raw/trx50_final_20261218/e5): 64 threads in
# one process took 676 s (once over 3300 s) with 62 threads waiting at the GC
# safepoint, so the cap bounds the coordinator. The pool's workers are single
# thread unless memory-bound: 8 workers x 8 threads ran 152-161 s clean but hit
# a GC storm in 4 of 10 campaigns (283-425 s), while 64 x 1 ran clean at
# 150.6 s with 2.15 GB per process (133 GB of 250 GB in all). Only
# single-thread processes avoided the rare long GC tail (one sample spending
# 86-222 s in GC at 8 per process and at 16 x 4; worst 1.5 s at 64 x 1).
# ponytail: one constant for every workload, 8 is the best coordinator width
# measured, not a derived optimum; derive it from the measured GC share if
# another workload disagrees.
const _MAX_SAMPLES_PER_PROCESS = 8

# The garbage-collection share of a process's wall time above which a process
# is too wide, for threads-preferred campaigns that could also use the process
# route. Measured on trx50 (same Mars campaign): 8 samples per process spent
# 7-9% of wall time in GC and 64 spent 37-73%, and the 64-wide campaign ran
# 676 s against 150-161 s for 8 wide.
# ASSUMED: 0.15, between the clean and the collapsing widths; no run measured
# the crossover.
# ponytail: one prior for every workload; measure the share at two widths if a
# workload's collapse sets in below it.
const _GC_SHARE_HIGH = 0.15

# Whether a campaign that prefers threads is too allocation-heavy for all its
# threads in one process. GC is stop-the-world and its collections scale with
# the total allocation rate, so the share at `nthreads` is predicted as
# `g * nthreads / w0` from the share `g` measured at width `w0`. The share is
# a classifier only, not a width: the mean hides the rare long GC tail (one
# sample spending 86-222 s in GC at 8 per process with a mean share of 0.04-0.08;
# also at 16x4), and only single-thread processes avoided the tail (64x1: worst
# 1.5 s). A heavy campaign therefore keeps one coordinator sample and leaves the
# other cores to single-thread workers.
_heavy_for_gc_share(g::Float64, w0::Int, nthreads::Int)::Bool = g * nthreads / w0 > _GC_SHARE_HIGH

"""
    _campaign_layout(n, nthreads, concurrent, process_route, held, held_slots, caller_sized;
                     serialized=false, memory_workers=typemax(Int)) -> (locals, workers, slots)

Where a campaign of `n` samples runs: `locals` samples on the coordinator's
threads, and a pool of `workers` processes with `slots` samples each.
`concurrent` is the process route's core limit on concurrent samples (0 when
the route is not a candidate), `memory_workers` the processes memory allows
(kept apart from `concurrent` because it caps processes, not samples), `held`
and `held_slots` are the workers the pool already holds and their thread count.

A pool that holds workers, or that the caller sized, is used as it is. A pool
the router sizes itself, on a process-preferred route, keeps the coordinator at
most `_MAX_SAMPLES_PER_PROCESS` samples and gives the rest of `concurrent` to
single-thread workers. Only when `memory_workers` is below that count do the
workers take `cld(count, memory_workers)` slots each, hybrid workers, with the
count itself held to `_MAX_SAMPLES_PER_PROCESS` per process. When threads are
preferred the coordinator keeps all its threads and the pool, if the earn check
starts it, is single-thread workers that replace them. With no candidate there
is no alternative layout, so the threads are not capped. A `serialized`
(lock-bound native GRAM) coordinator keeps at most one sample once the pool
joins (`mixed_local_slots`), so the pool carries all of `concurrent`.
"""
function _campaign_layout(n::Int, nthreads::Int, concurrent::Int, process_route::Bool,
                          held::Int, held_slots::Int, caller_sized::Bool;
                          serialized::Bool=false, memory_workers::Int=typemax(Int))
    wanted = min(concurrent, n)
    locals = min(n, nthreads)
    process_route && wanted > 0 && (locals = min(locals, _MAX_SAMPLES_PER_PROCESS))
    if held > 0 || caller_sized
        workers = cld(wanted, held_slots)
        return (locals=locals, workers=caller_sized ? min(workers, held) : workers, slots=held_slots)
    end
    # The coordinator's slots count against the limit, unless they alone exceed
    # it: then the pool is sized by the limit and takes the coordinator's place
    # once it joins.
    pool_concurrent = process_route && !serialized && wanted > locals ? wanted - locals : wanted
    # Nothing is queued behind a coordinator that takes every sample.
    (pool_concurrent > 0 && n > locals) || return (locals=locals, workers=0, slots=1)
    process_route || return (locals=locals, workers=pool_concurrent, slots=1)
    memory_workers = clamp(memory_workers, 1, pool_concurrent)  # also keeps the product below from overflowing
    pool_concurrent = min(pool_concurrent, _MAX_SAMPLES_PER_PROCESS * memory_workers)
    workers = min(pool_concurrent, memory_workers)
    return (locals=locals, workers=workers, slots=cld(pool_concurrent, workers))
end

# The first samples to finish run ahead of the contended ones: on the 12-thread
# smoke run (8 samples of 8 spacecraft at once) the first took 12.7 s and the
# rest about 27 s, so the rate after them is optimistic by about 2x. ASSUMED:
# the same factor for other workloads.
# ponytail: one factor; measure the rate over a full wave if it misprices.
const _JOIN_MARGIN = 2.0

# Workers the pool can start for a campaign whose queue holds `remaining`
# samples at the threads' `rate`: those that will find a sample when they are
# ready, `startup_s` from now.
function _joinable_workers(remaining::Int, rate::Float64, startup_s::Float64, slots::Int, pool_cap::Int)::Int
    left = remaining - rate * startup_s * _JOIN_MARGIN
    left > 0 || return 0
    return min(pool_cap, cld(floor(Int, left), slots))
end

# The workers the router would add lack the setup the caller gave its own (see
# `ProcessPool.caller_sized`), so a caller-sized pool is not grown.
_router_pool_cap(pool::ProcessPool, wanted::Int)::Int =
    pool.caller_sized ? min(wanted, lock(() -> length(pool.workers), pool.lock)) : wanted

function _pool_startup_estimate(pool::ProcessPool, workers::Int)::Float64
    lock(() -> length(pool.workers), pool.lock) >= workers && return 0.0
    measured = _POOL_STARTUP_S[]
    return isnan(measured) ? _POOL_STARTUP_DEFAULT_S : measured
end

mutable struct _EarnedDispatch
    const jobs::Channel{Tuple{Int, Any}}
    const samples::Vector{Union{Nothing, MonteCarloSampleResult}}
    const locals::Int
    const first_check::Int   # samples done before the earn check
    const allowed_locals::Base.Threads.Atomic{Int}
    const workers_open::Base.Threads.Atomic{Bool}
    const stop::Base.Threads.Atomic{Bool}
    const done::Base.Threads.Atomic{Int}
    const worker_done::Base.Threads.Atomic{Int}
    const live_feeders::Base.Threads.Atomic{Int}   # worker feeders that have not returned
    const started_ns::UInt64
    const gc_start_ns::UInt64
    const lock::ReentrantLock
    # Guarded by `lock` from here on.
    phase::Symbol            # :threads, :starting, :joined, :compare, :final
    threads_rate::Float64    # samples per second, threads only
    window_ns::UInt64
    window_done::Int
    workers::Vector{Int}
    pool_tasks::Vector{Task}
    caching_pool::Union{Nothing, CachingPool}
    kept::Bool
    finished::Bool
    local_cap::Int           # coordinator samples when no pool runs; `locals` unless the width rule changed it
    join_cap::Int            # most coordinator samples beside a joined pool; `locals` unless the width rule lowered it
    width_start::Int         # samples at the start when the width rule is pending, else 0
end

# `width_start` > 0 starts the coordinator at that many samples, to be widened
# by `_decide_width!` once the first sample has measured its GC share.
function _EarnedDispatch(seeds::Vector, locals::Int; first_check::Int=locals, width_start::Int=0)
    jobs = Channel{Tuple{Int, Any}}(length(seeds))
    for (index, seed) in enumerate(seeds)
        put!(jobs, (index, seed))
    end
    close(jobs)
    return _EarnedDispatch(
        jobs, Vector{Union{Nothing, MonteCarloSampleResult}}(nothing, length(seeds)), locals, first_check,
        Base.Threads.Atomic{Int}(width_start > 0 ? width_start : locals), Base.Threads.Atomic{Bool}(true),
        Base.Threads.Atomic{Bool}(false), Base.Threads.Atomic{Int}(0), Base.Threads.Atomic{Int}(0),
        Base.Threads.Atomic{Int}(0), time_ns(), Base.gc_time_ns(), ReentrantLock(),
        :threads, 0.0, UInt64(0), 0, Int[], Task[], nothing, false, false, locals, locals, width_start)
end

@inline _seconds_since(ns::UInt64)::Float64 = (time_ns() - ns) / 1.0e9

# A feeder's remote call throws only for a transport or worker failure (a
# killed worker, a closure that cannot be deserialized there): the sample
# function's own exception is caught by `_run_monte_carlo_sample` on the worker
# and comes back as a failed sample value. So any throw here is the pool's
# fault, not the sample's, and the campaign finishes on threads.
function _pool_failed!(d::_EarnedDispatch, err)
    lock(d.lock) do
        d.phase = :final
        d.kept = false
        if d.workers_open[]
            d.workers_open[] = false
            d.allowed_locals[] = d.local_cap
            @warn "A process-pool worker failed; the campaign continues on threads." exception=err
        end
    end
    return nothing
end

function _earned_consume!(d::_EarnedDispatch, run, class::Symbol, ordinal::Int, fail_fast::Bool, step;
                          fallback=run)
    try
        _earned_consume_loop!(d, run, class, ordinal, fail_fast, step, fallback)
    finally
        if class === :worker && Base.Threads.atomic_sub!(d.live_feeders, 1) == 1 && isready(d.jobs)
            # No feeder is left to drain the queue, so parked threads must.
            d.allowed_locals[] = d.local_cap
        end
    end
    return nothing
end

function _earned_consume_loop!(d::_EarnedDispatch, run, class::Symbol, ordinal::Int, fail_fast::Bool, step, fallback)
    while true
        fail_fast && d.stop[] && return nothing
        if class === :local
            # ponytail: a parked thread polls; use a Condition if it shows in profiles.
            while ordinal > d.allowed_locals[]
                isready(d.jobs) || return nothing
                fail_fast && d.stop[] && return nothing
                sleep(0.02)
            end
        else
            d.workers_open[] || return nothing
        end
        job = try
            take!(d.jobs)
        catch
            return nothing
        end
        index, seed = job
        pool_failed = false
        sample = try
            _stamp_finished(run(index, seed))
        catch err
            class === :worker || rethrow()
            pool_failed = true
            _pool_failed!(d, err)
            _stamp_finished(fallback(index, seed))
        end
        d.samples[index] = sample
        Base.Threads.atomic_add!(d.done, 1)
        class === :worker && !pool_failed && Base.Threads.atomic_add!(d.worker_done, 1)
        if fail_fast && !sample.success
            d.stop[] = true
            return nothing
        end
        pool_failed && return nothing
        step()
        # A sample rarely yields, so without this the task that starts the
        # pool, and the workers' feeders, would wait for the queue to drain.
        yield()
    end
end

# Samples per second of the coordinator's threads. A check before the first
# full wave (lock-bound native GRAM checks after one sample) must still count
# the samples in flight, or the rate is one sample's worth and the queue looks
# locals-fold longer.
function _threads_rate(d::_EarnedDispatch, remaining::Int)::Float64
    running = max(d.done[], min(d.allowed_locals[], d.done[] + remaining))
    return running / _seconds_since(d.started_ns)
end

# The decision points, run by the consumer that finished a sample.
function _earned_step!(d::_EarnedDispatch, start_pool)
    lock(d.lock) do
        if d.phase === :threads && d.done[] >= d.first_check
            remaining = Base.n_avail(d.jobs)
            rate = _threads_rate(d, remaining)
            d.threads_rate = rate
            start_pool(remaining, rate) && (d.phase = :starting)
        elseif d.phase === :starting && d.done[] >= d.first_check
            # A pool started at once still needs the threads' own rate for the
            # comparison; the last one measured before it joins stands.
            d.threads_rate = _threads_rate(d, Base.n_avail(d.jobs))
        elseif d.phase === :joined && d.worker_done[] >= length(d.workers)
            # Each worker's first sample carries its compilation; the comparison
            # window starts after it.
            d.window_ns = time_ns()
            d.window_done = d.done[]
            d.phase = :compare
        elseif d.phase === :compare &&
               d.done[] - d.window_done >= length(d.workers) + d.allowed_locals[]
            rate = (d.done[] - d.window_done) / _seconds_since(d.window_ns)
            d.kept = rate * _POOL_KEEP_MARGIN >= d.threads_rate
            if !d.kept
                d.workers_open[] = false
                d.allowed_locals[] = d.local_cap
            end
            _dispatch_trace_enabled() && println(
                "[earned] compare mixed_rate=$(round(rate; digits=3))/s " *
                "threads_rate=$(round(d.threads_rate; digits=3))/s kept=$(d.kept)" *
                (d.threads_rate == 0.0 ? " (no threads sample finished before the join)" : ""))
            d.phase = :final
        end
    end
    return nothing
end

# The process's GC time as a share of the campaign's wall time so far.
function _gc_share(d::_EarnedDispatch)::Float64
    wall_ns = max(time_ns() - d.started_ns, UInt64(1))
    return (Base.gc_time_ns() - d.gc_start_ns) / wall_ns
end

# Sets the coordinator's width once its first sample has finished, for a
# campaign that started `d.width_start` wide: all its threads when the campaign
# is cheap, one sample beside the pool once it joins when it is heavy (see
# `_heavy_for_gc_share`). Then asks `widen_pool(W, remaining, rate)` to start a
# pool for the cores the coordinator leaves, at once. Returns whether the pool is starting.
# ponytail: the first sample can carry compilation GC, which overstates the share
# and can call a cheap campaign heavy; the pool then takes the cores, and the
# compare step withdraws it if threads were faster.
function _decide_width!(d::_EarnedDispatch, nthreads::Int, widen_pool; share=() -> _gc_share(d))::Bool
    lock(d.lock) do
        (d.width_start > 0 && d.done[] >= 1) || return false
        w0 = d.width_start
        d.width_start = 0
        g = share()
        heavy = _heavy_for_gc_share(g, w0, nthreads)
        width = heavy ? 1 : nthreads
        remaining = Base.n_avail(d.jobs)
        rate = _threads_rate(d, remaining)   # at width w0, which the samples in flight ran at
        d.threads_rate = rate
        # A heavy campaign keeps its start width until the pool is ready: dropping
        # to one sample at once measured 4.0 s against 0.42 s on 64 samples of
        # 70 ms, because the first window's GC share was inflated (0.44-0.64).
        d.join_cap = width
        d.local_cap = heavy ? w0 : width
        heavy || (d.allowed_locals[] = width)
        _dispatch_trace_enabled() && println(
            "[earned] width gc_share=$(round(g; digits=3)) w0=$(w0) heavy=$(heavy) W=$(width)")
        width < nthreads && widen_pool(width, remaining, rate) && (d.phase = :starting)
        return d.phase === :starting
    end
end

function _earned_join!(d::_EarnedDispatch, f, workers::Int, slots_per_worker::Int, features::OuterRouteFeatures,
                       tuning::OuterRouteTuning, fail_fast::Bool, step)
    pool = campaign_process_pool()
    grows = length(pool.workers) < workers
    t0 = time_ns()
    # The implicit first-sample warm-up of the static process route is skipped
    # here: it runs serially per worker, and each worker's first sample is
    # left out of the comparison instead. An explicit PROCESS_WARMUP still runs.
    warm = PROCESS_WARMUP[]
    warmup_fn = (warm === nothing || warm === false) ? nothing : warm
    ids = try
        _grow_process_pool!(pool, workers; threads_per_worker=slots_per_worker,
                                   warmup_fn=warmup_fn, warmup_concurrent=true)
    catch err
        @warn "The process pool could not start; the campaign continues on threads." exception=(err, catch_backtrace())
        lock(() -> (d.phase = :final), d.lock)
        return nothing
    end
    grows && (_POOL_STARTUP_S[] = _seconds_since(t0))
    runner = _make_dispatch_runner(f)
    # See `_runner_unreadable`: feeders on workers that cannot read the runner stall.
    if (err = _runner_unreadable(ids[1:min(workers, length(ids))], runner)) !== nothing
        _pool_failed!(d, err)
        return nothing
    end
    lock(d.lock) do
        if d.finished || !isready(d.jobs)
            _dispatch_trace_enabled() && println(
                "[earned] pool discarded: the queue was empty when $(length(ids)) workers were ready " *
                "startup=$(round(_seconds_since(t0); digits=2))s")
            d.phase = :final
            return nothing
        end
        # The remainder at decision time is stale by the start's duration.
        slots = pool.threads_per_worker
        active = ids[1:min(workers, length(ids), cld(Base.n_avail(d.jobs), slots))]
        remote = slots > 1 ? _spawn_on_worker(runner) : runner
        caching_pool = CachingPool(repeat(active, slots))
        d.caching_pool = caching_pool
        d.workers = active
        d.allowed_locals[] = min(d.join_cap, ParallelProfiles.mixed_local_slots(features, tuning, length(active); slots_per_worker=slots))
        d.phase = :joined
        _dispatch_trace_enabled() && println(
            "[earned] pool joined workers=$(length(active)) locals=$(d.allowed_locals[]) " *
            "startup=$(round(_seconds_since(t0); digits=2))s remaining=$(Base.n_avail(d.jobs))")
        d.live_feeders[] = length(active) * slots
        for (ordinal, _) in enumerate(active), _ in 1:slots
            run = (index, seed) -> remotecall_fetch(remote, caching_pool, index, seed)
            push!(d.pool_tasks, Base.Threads.@spawn _earned_consume!(d, run, :worker, ordinal, fail_fast, step; fallback=runner))
        end
    end
    return nothing
end

# A sample a thread has taken cannot move, and a one-wave campaign leaves
# nothing for a pool that joins after the first wave. So when the route rule
# prefers processes (native GRAM point density always does) and the pool costs
# nothing to use, the campaign starts on it. Cold, the threads start and the
# earn check decides after the first samples.
_starts_on_warm_pool(route::Symbol, pool_cap::Int, startup_s::Float64, min_workers::Int) =
    route === :process && pool_cap >= min_workers && startup_s == 0.0

# Coordinator samples at the start of a campaign whose width is decided after
# its first sample, or 0 when the width is not in question: the process route is
# preferred (capped by the layout), no pool could serve it, the GRAM lock
# serializes it, or the pool is held or the caller's (the layout takes it as it is).
_initial_width(route::Symbol, process_candidate::Bool, serialized::Bool, held::Int,
               caller_sized::Bool, locals::Int)::Int =
    (route === :threads && process_candidate && !serialized && held == 0 && !caller_sized &&
     locals > _MAX_SAMPLES_PER_PROCESS) ? _MAX_SAMPLES_PER_PROCESS : 0

# Samples the coordinator takes beside a pool that is already warm: its layout's
# share, as when a pool joins, and none when the pool uses every core.
_warm_local_slots(locals::Int, features::OuterRouteFeatures, tuning::OuterRouteTuning,
                  workers::Int, slots::Int)::Int =
    min(locals, ParallelProfiles.mixed_local_slots(features, tuning, workers; slots_per_worker=slots))

# Workers to start before any sample has run: those that will find a queued
# sample when ready. No rate is measured yet, so one sample per thread per
# startup is assumed (ASSUMED); the compare phase measures the real rate. A warm
# pool (zero startup) is handled by the static runner, not here.
_workers_at_once(n::Int, locals::Int, startup_s::Float64, slots::Int, pool_cap::Int)::Int =
    startup_s > 0.0 && n > locals ?
        _joinable_workers(n - locals, locals / startup_s, startup_s, slots, pool_cap) : 0

function _dispatch_earned(f, seeds::Vector, locals::Int, pool_cap::Int,
                          features::OuterRouteFeatures, tuning::OuterRouteTuning;
                          fail_fast::Bool, first_check::Int=locals,
                          slots::Int=campaign_process_pool().threads_per_worker,
                          start_now::Bool=false, width_start::Int=0)
    d = _EarnedDispatch(seeds, locals; first_check=first_check, width_start=width_start)
    pool = campaign_process_pool()
    trace = _dispatch_trace_enabled()
    # The pool's size limit; the width rule lowers it to the cores the coordinator leaves.
    cap = Ref(pool_cap)
    local step
    launch = workers -> begin
        _POOL_RENT_S[] = 0.0
        Base.Threads.@spawn _earned_join!(d, f, workers, slots, features, tuning, fail_fast, step)
    end
    start_pool = (remaining, rate) -> begin
        cap[] >= _min_pool_workers(pool, slots) || return false
        startup = _pool_startup_estimate(pool, cap[])
        rent = _pool_rent(_seconds_since(d.started_ns), remaining, rate)
        earned = _pool_earned(rent, startup)
        # A pool that is ready after the queue has drained serves no sample of
        # this campaign, and the campaigns after it earn their own start.
        workers = _joinable_workers(remaining, rate, startup, slots, cap[])
        joins = workers >= _min_pool_workers(pool, slots)
        trace && (earned || d.done[] == d.first_check) && println(
            "[earned] wave done=$(d.done[]) rate=$(round(rate; digits=3))/s remaining=$(remaining) " *
            "rent=$(round(rent; digits=2))s startup_est=$(round(startup; digits=2))s earned=$(earned) " *
            "joinable_workers=$(workers)")
        earned && joins || return false
        launch(workers)
        return true
    end
    nthreads = Base.Threads.nthreads()
    widen_pool = (width, remaining, rate) -> begin
        cap[] = min(pool_cap, nthreads - width)
        cap[] >= _min_pool_workers(pool, slots) || return false
        startup = _pool_startup_estimate(pool, cap[])
        workers = _joinable_workers(remaining, rate, startup, slots, cap[])
        workers >= _min_pool_workers(pool, slots) || return false
        launch(workers)
        return true
    end
    step = () -> begin
        _decide_width!(d, nthreads, widen_pool)
        _earned_step!(d, start_pool)
    end
    if start_now
        startup = _pool_startup_estimate(pool, pool_cap)
        workers = _workers_at_once(length(seeds), locals, startup, slots, pool_cap)
        trace && println("[earned] start at once startup_est=$(round(startup; digits=2))s joinable_workers=$(workers)")
        if workers >= _min_pool_workers(pool, slots)
            d.phase = :starting
            launch(workers)
        end
    end
    run_local = _make_dispatch_runner(f)
    local_tasks = [Base.Threads.@spawn _earned_consume!(d, run_local, :local, k, fail_fast, step)
                   for k in 1:locals]
    foreach(wait, local_tasks)
    # Locals end only when the queue is drained (or on fail_fast), so a feeder
    # registered after this point finds nothing to take. A pool still starting
    # is left to finish in the background: the next campaign finds it warm.
    unearned, pool_tasks = lock(d.lock) do
        d.finished = true
        d.phase === :threads, copy(d.pool_tasks)
    end
    foreach(wait, pool_tasks)
    elapsed_s = _seconds_since(d.started_ns)
    pool_cap >= _min_pool_workers(pool, slots) && unearned && Base.Threads.atomic_add!(_POOL_RENT_S, elapsed_s)
    if d.caching_pool !== nothing
        Distributed.clear!(d.caching_pool)
        _collect_on_workers(d.workers)
    end
    _GC_DEBT[] = true
    completed = MonteCarloSampleResult[s for s in d.samples if s !== nothing]
    # Finished tasks can keep `d` reachable after the campaign (a worker thread
    # holds its last task), and a merge that drops a member's rows from the
    # returned samples must not find them still held here.
    fill!(d.samples, nothing)
    fail_fast && _throw_first_monte_carlo_failure(completed)
    if d.kept
        local_slots = d.allowed_locals[]
        return MonteCarloResult(completed, elapsed_s, length(d.workers) + local_slots;
                                route=:process, local_slots=local_slots)
    end
    return MonteCarloResult(completed, elapsed_s, locals)
end

# A forced plan, "threads@w8" or "process@w32+l4" (an optional "+bB" sets the
# inner budget), replaces the decision. For studies and tests; not a user
# setting.
function _forced_campaign_plan(n::Int)
    raw = ParallelProfiles.forced_plan().campaign
    raw === nothing && return nothing
    isempty(strip(raw)) && return nothing
    m = match(r"^(threads|process|none)@w(\d+)(?:\+l(\d+))?(?:\+b(\d+))?$", strip(raw))
    m === nothing && throw(ArgumentError(
        "A forced campaign plan looks like \"threads@w8\" or \"process@w32+l4\"; got \"$(raw)\"."))
    route = Symbol(m[1])
    workers = min(parse(Int, m[2]), n)
    route === :process || (workers = min(workers, Base.Threads.nthreads()))
    local_slots = m[3] === nothing ? 0 : parse(Int, m[3])
    budget = m[4] === nothing ? max(1, fld(Base.Threads.nthreads(), workers + local_slots)) : parse(Int, m[4])
    return (route=route, threads=workers, inner_thread_budget=budget,
            local_slots=local_slots, gc_first=true)
end

# The router's layout for a campaign of `n` samples, from the workload's
# features and the pool's state. `_run_campaign_earned` and `start_campaign_pool`
# both call it, so a pool started early is the one the campaign would build.
function _router_layout(n::Int, features::OuterRouteFeatures, tuning::OuterRouteTuning,
                        held::Int, held_slots::Int, caller_sized::Bool)
    nthreads = Base.Threads.nthreads()
    candidates = outer_route_candidates(
        features; tuning=tuning, machine_class=ParallelProfiles._machine_parallel_class(),
        threads_available=nthreads > 1, parallel_enabled=true)
    route = ParallelProfiles.default_outer_route(
        features; tuning=tuning, machine_class=ParallelProfiles._machine_parallel_class(),
        threads_available=nthreads > 1, parallel_enabled=true)
    # The core limit and the memory cap on processes stay apart:
    # `effective_process_workers` is their minimum, which would turn a
    # memory-bound pool into fewer samples instead of multi-thread workers.
    memory_workers = :process in candidates ? ParallelProfiles.effective_process_workers(features, tuning) : 0
    cores = ParallelProfiles._outer_process_core_cap()
    concurrent = :process in candidates ? (memory_workers < cores ? cores : tuning.process_max_workers) : 0
    # Lock-bound native GRAM serializes its density calls across threads, so its
    # first sample already tells the earn check all it needs.
    serialized = ParallelProfiles._native_gram_lock_bound(features)
    layout = _campaign_layout(n, nthreads, concurrent, route === :process, held, held_slots, caller_sized;
                              serialized=serialized, memory_workers=memory_workers)
    return (; route, serialized, process_candidate=:process in candidates, layout...)
end

# The pending `start_campaign_pool` task, if any. A campaign waits for it so it
# finds the workers instead of racing the start for the pool's lock.
const _EARLY_POOL_START = Ref{Union{Nothing, Task}}(nothing)

"""
    start_campaign_pool(features::OuterRouteFeatures; warmup=nothing) -> Union{Nothing, NamedTuple}

Start, in the background, the worker pool that [`run_monte_carlo`](@ref) would
build for a campaign described by `features` (from [`campaign_route_features`](@ref),
with `samples` set), so the workers load and warm up while the script does its
own setup. Call it at the top of the script. The later `run_monte_carlo` call
with the same `features` waits for the start if it is still running and uses
the pool warm.

`warmup` is a zero-argument callable run on each new worker, the same as
[`PROCESS_WARMUP`](@ref); a task running in the background cannot see that
scoped value, so pass it here.

Returns the planned layout `(locals, workers, slots)`, or `nothing`, having
done nothing, when the campaign would not use a router-built pool: the route is
not the process route, the pool already holds workers or was sized by the
caller, `features` carry no sample count, or a forced plan is set. The pool
stays the router's, so a campaign whose features differ behaves as if this
call had not been made. A failed start only warns when the campaign begins.
"""
function start_campaign_pool(features::OuterRouteFeatures; warmup=nothing)
    n = features.montecarlo_samples
    (n > 0 && _forced_campaign_plan(n) === nothing) || return nothing
    pool = campaign_process_pool()
    held, held_slots, caller_sized = lock(
        () -> (length(pool.workers), pool.threads_per_worker, pool.caller_sized), pool.lock)
    # A caller-sized pool gets no workers from the layout, so it needs no check here.
    held == 0 || return nothing
    features = _campaign_features_for_routing(features, n)
    layout = _router_layout(n, features, _campaign_route_tuning(), held, held_slots, caller_sized)
    (layout.route === :process && layout.workers >= _min_pool_workers(pool, layout.slots)) || return nothing
    _EARLY_POOL_START[] = Base.Threads.@spawn _grow_process_pool!(
        pool, layout.workers; threads_per_worker=layout.slots, warmup_fn=warmup, warmup_concurrent=true)
    return (locals=layout.locals, workers=layout.workers, slots=layout.slots)
end

# Waits for a pending early start. A failed one leaves the pool as it was, so
# the campaign goes on as if the call had not been made.
function _await_early_pool_start!()
    task = _EARLY_POOL_START[]
    task === nothing && return nothing
    _EARLY_POOL_START[] = nothing
    try
        wait(task)
    catch err
        @warn "The early process pool start failed; the campaign continues without it." exception=(err, catch_backtrace())
    end
    return nothing
end

function _run_campaign_earned(f, seeds::Vector, features::OuterRouteFeatures,
                              tuning::OuterRouteTuning; fail_fast::Bool)::MonteCarloResult
    n = length(seeds)
    forced = _forced_campaign_plan(n)
    if forced !== nothing
        spec = MonteCarloSpec(seeds=seeds, threads=forced.threads, fail_fast=fail_fast)
        return _run_campaign_with_route_env(f, spec, forced)
    end
    pool = campaign_process_pool()
    _await_early_pool_start!()
    held, held_slots, caller_sized = lock(
        () -> (length(pool.workers), pool.threads_per_worker, pool.caller_sized), pool.lock)
    nthreads = Base.Threads.nthreads()
    (; route, serialized, process_candidate, locals, workers, slots) = _router_layout(
        n, features, tuning, held, held_slots, caller_sized)
    pool_cap = workers
    if n == 1 || (locals == 1 && pool_cap < _min_pool_workers(pool, slots))
        return run_monte_carlo(f, MonteCarloSpec(seeds=seeds, threads=1, fail_fast=fail_fast))
    end
    if _starts_on_warm_pool(route, pool_cap, _pool_startup_estimate(pool, pool_cap), _min_pool_workers(pool, slots))
        # The static runner reads `threads` as concurrent samples and converts
        # back to workers itself.
        concurrent = min(pool_cap * slots, n)
        # The coordinator takes its layout's share of the samples beside the pool,
        # as it does when the pool joins; a pool that uses every core leaves it none.
        local_slots = _warm_local_slots(locals, features, tuning, pool_cap, slots)
        plan = (route=:process, threads=concurrent, inner_thread_budget=max(1, fld(nthreads, pool_cap)),
                local_slots=local_slots, gc_first=true)
        return _run_campaign_with_route_env(f, MonteCarloSpec(seeds=seeds, threads=concurrent, fail_fast=fail_fast), plan)
    end
    # A threads-preferred campaign that a router-built pool could also serve
    # starts narrow: its first sample measures the GC share that sets the width.
    width_start = _initial_width(route, process_candidate, serialized, held, caller_sized, locals)
    return with_outer_split_share(split_share(locals)) do
        _dispatch_earned(f, seeds, locals, pool_cap, features, tuning;
                         fail_fast=fail_fast, first_check=serialized ? 1 : locals,
                         slots=slots, start_now=route === :process && held == 0 && !caller_sized,
                         width_start=width_start)
    end
end
