module EarnedDispatchTests

# The campaign allocation: threads first, the process pool only when the
# remaining work earns its startup, withdrawn when it is measured slower.
# No test here starts a worker; the join is driven through the dispatch state.

using Test
using SpaceAGORA

const SC = SpaceAGORA.SimulationCampaigns
const PP = SpaceAGORA.ParallelProfiles

const T = Threads.nthreads()

@testset "a short campaign runs on threads and never starts the pool" begin
    pool_before = length(SC.campaign_process_pool().workers)
    n = max(2, T)
    r = SC.run_monte_carlo(x -> 2x, 1:n)
    @test [s.value for s in r.samples] == 2 .* (1:n)
    @test r.threads == (T > 1 ? min(n, T) : 1)
    @test r.route in (:threads, :none)
    @test length(SC.campaign_process_pool().workers) == pool_before
end

@testset "one sample runs serially" begin
    r = SC.run_monte_carlo(x -> x, [7])
    @test r.threads == 1
    @test r.samples[1].value == 7
end

@testset "the pool earns its start once the rent reaches one startup" begin
    @test SC._pool_earned(15.0, 15.0)
    @test !SC._pool_earned(14.99, 15.0)
    @test SC._pool_earned(0.0, 0.0)          # a warm pool is always earned
end

# m one-wave campaigns of threaded time R, pool time beta*R, start price B. The
# decision comes at each campaign's end; an unearned campaign adds R to the
# rent, as `_dispatch_earned` does. Offline best: start at once, or never.
function lifetime_costs(R, beta, B, m)
    SC._POOL_RENT_S[] = 0.0
    alg, bought = 0.0, false
    for _ in 1:m
        if bought
            alg += beta * R
            continue
        end
        alg += R
        if SC._pool_earned(SC._pool_rent(R, 0, 1.0), B)
            alg += B
            bought = true
        else
            SC._POOL_RENT_S[] += R
        end
    end
    return alg, min(m * R, B + beta * m * R)
end

@testset "the earn rule pays at most twice the best plan over a process's life" begin
    saved = SC._POOL_RENT_S[]
    try
        worst = maximum(Iterators.product((0.0, 0.05, 0.43, 0.9), (0.1, 0.79, 5.0), 1:400)) do (beta, R, m)
            alg, opt = lifetime_costs(R, beta, 15.0, m)
            (alg - R) / opt        # one campaign's rent is paid before its decision
        end
        @test worst <= 2.0 + 1e-9    # the bound is reached (beta = 0), so allow rounding
    finally
        SC._POOL_RENT_S[] = saved
    end
end

@testset "an unearned check is repeated at the next sample" begin
    d = SC._EarnedDispatch(collect(1:20), 4)
    d.done[] = 4
    SC._earned_step!(d, (_, _) -> false)
    @test d.phase === :threads
    d.done[] = 5
    SC._earned_step!(d, (_, _) -> true)
    @test d.phase === :starting
end

@testset "a campaign that does not start the pool adds its time to the rent" begin
    saved = (SC._POOL_RENT_S[], SC._POOL_STARTUP_S[])
    SC._POOL_RENT_S[] = 0.0
    SC._POOL_STARTUP_S[] = 1.0e9
    try
        tuning = PP.OuterRouteTuning(process_max_workers=2)
        # The earn check's path (a pool that starts at once beside a long queue
        # is a different decision, see `_workers_at_once`).
        features = SC.campaign_route_features(samples=16, density_family="exponential", mission_time_s=1000.0)
        r = SC._dispatch_earned(x -> x, collect(1:16), min(4, T), 2, features, tuning;
                                fail_fast=false, slots=1)
        if T > 1 && length(SC.campaign_process_pool().workers) < 2
            @test SC._POOL_RENT_S[] == r.elapsed_s
        else
            @test_skip SC._POOL_RENT_S[] == r.elapsed_s   # serial or warm: no rent accrues
        end
    finally
        SC._POOL_RENT_S[], SC._POOL_STARTUP_S[] = saved
    end
end

@testset "samples keep their order when the pool is not earned" begin
    saved = SC._POOL_STARTUP_S[]
    SC._POOL_STARTUP_S[] = 1.0e9
    try
        n = 4T + 3
        r = SC.run_monte_carlo(x -> x + 1, 1:n)
        @test [s.value for s in r.samples] == (1:n) .+ 1
        @test r.route in (:threads, :none)
    finally
        SC._POOL_STARTUP_S[] = saved
    end
end

@testset "the earn rule prices a warm pool at zero" begin
    pool = SC.campaign_process_pool()
    @test SC._pool_startup_estimate(pool, length(pool.workers)) == 0.0
    @test SC._pool_startup_estimate(pool, length(pool.workers) + 1) > 0.0
end

@testset "a campaign starts on the pool only when it is warm and the route rule prefers processes" begin
    @test SC._starts_on_warm_pool(:process, 8, 0.0, 2)
    @test !SC._starts_on_warm_pool(:process, 8, 2.5, 2)      # cold pool: threads first
    @test !SC._starts_on_warm_pool(:threads, 8, 0.0, 2)      # threads preferred
    @test !SC._starts_on_warm_pool(:process, 1, 0.0, 2)      # no second single-thread worker
    @test SC._starts_on_warm_pool(:process, 1, 0.0, 1)       # one hybrid worker is a pool
    # Native GRAM point density is routed to processes by the rule itself.
    gram = PP.OuterRouteFeatures(category="montecarlo", montecarlo_samples=64, density_family="gram_point")
    route = PP.default_outer_route(gram; machine_class=:small)
    @test route === :process
    @test SC._starts_on_warm_pool(route, 8, 0.0, 2)
end

# Drives the compare phase with fabricated rates: a pool slower than the
# threads by more than the margin is withdrawn and the parked threads return.
function compared(threads_rate, mixed_samples, mixed_seconds)
    d = SC._EarnedDispatch(collect(1:100), 4)
    d.phase = :compare
    d.threads_rate = threads_rate
    d.workers = [101, 102]
    d.allowed_locals[] = 1
    d.window_done = 0
    d.window_ns = time_ns() - round(UInt64, mixed_seconds * 1e9)
    d.done[] = mixed_samples
    SC._earned_step!(d, (_, _) -> false)
    return d
end

@testset "the pool is kept only where it is measured faster" begin
    slow = compared(10.0, 4, 1.0)     # 4/s against 10/s
    @test !slow.kept
    @test !slow.workers_open[]
    @test slow.allowed_locals[] == 4
    @test slow.phase === :final
    fast = compared(10.0, 40, 1.0)    # 40/s against 10/s
    @test fast.kept
    @test fast.workers_open[]
    @test fast.allowed_locals[] == 1
end

@testset "the first wave decides whether to start the pool" begin
    d = SC._EarnedDispatch(collect(1:20), 4)
    asked = Ref{Any}(nothing)
    d.done[] = 3
    SC._earned_step!(d, (rem, rate) -> (asked[] = (rem, rate); true))
    @test asked[] === nothing                   # wave not finished
    d.done[] = 4
    for _ in 1:4; take!(d.jobs); end
    SC._earned_step!(d, (rem, rate) -> (asked[] = (rem, rate); true))
    @test asked[][1] == 16
    @test d.phase === :starting
end

@testset "a lock-serialized campaign is checked after its first sample" begin
    d = SC._EarnedDispatch(collect(1:20), 4; first_check=1)
    asked = Ref{Any}(nothing)
    d.done[] = 1
    take!(d.jobs)
    SC._earned_step!(d, (rem, rate) -> (asked[] = (rem, rate); true))
    @test asked[][1] == 19
    @test d.locals == 4
end

@testset "on a Julia with the GC bug the router sizes its pool as single-thread workers unless memory limits processes" begin
    layout(n, t, c; route=true, held=0, held_slots=1, caller=false, serialized=false, mem=typemax(Int)) =
        SC._campaign_layout(n, t, c, route, held, held_slots, caller; serialized=serialized, memory_workers=mem,
                            julia_version=v"1.12.1")
    # The coordinator keeps 8 until the pool joins and one after, so the pool takes the whole limit.
    @test layout(128, 64, 64) == (locals=8, workers=64, slots=1)
    @test layout(128, 64, 64; serialized=true) == (locals=8, workers=64, slots=1)
    @test layout(128, 32, 32) == (locals=8, workers=32, slots=1)
    @test layout(128, 12, 12) == (locals=8, workers=12, slots=1)
    @test layout(128, 2, 2) == (locals=2, workers=2, slots=1)      # limit within the coordinator's width
    @test layout(20, 64, 64) == (locals=8, workers=20, slots=1)    # starts are bounded by what is queued when the pool is ready
    @test layout(6, 64, 64) == (locals=6, workers=0, slots=1)      # the coordinator takes them all
    # Memory limits the processes: the same samples run as multi-thread workers.
    @test layout(128, 64, 64; mem=8) == (locals=8, workers=8, slots=8)
    @test layout(128, 64, 64; mem=1) == (locals=8, workers=1, slots=8)   # at most S samples per process
    @test layout(128, 64, 64; mem=64) == (locals=8, workers=64, slots=1)
    # Threads preferred: the coordinator keeps its threads, and single-thread workers replace them if earned.
    @test layout(128, 64, 64; route=false) == (locals=64, workers=64, slots=1)
    # No process candidate: threads only, uncapped.
    @test layout(128, 64, 0) == (locals=64, workers=0, slots=1)
    # A pool that holds workers, or the caller sized, is used as it is.
    @test layout(128, 64, 64; held=4, held_slots=4) == (locals=8, workers=16, slots=4)
    @test layout(128, 64, 64; held=2, held_slots=4, caller=true) == (locals=8, workers=2, slots=4)
end

@testset "on a fixed Julia the router picks the pool's processes by estimated end-to-end time" begin
    layout(n, t, c; route=true, held=0, held_slots=1, caller=false, mem=typemax(Int)) =
        SC._campaign_layout(n, t, c, route, held, held_slots, caller; memory_workers=mem, julia_version=v"1.12.7")
    # Fewer processes of several threads beat one per core: start-up grows per process, GC per extra thread.
    @test layout(128, 64, 64) == (locals=8, workers=8, slots=8)
    @test layout(1024, 64, 64) == (locals=8, workers=32, slots=2)   # more samples per core, fewer threads per process
    @test layout(24, 12, 12) == (locals=8, workers=3, slots=4)      # fewer samples, fewer processes
    @test layout(128, 12, 12) == (locals=8, workers=12, slots=1)    # single-thread when it is cheapest
    # Memory still caps the processes, and a slot count above the old per-process cap is allowed.
    @test layout(128, 64, 64; mem=4) == (locals=8, workers=4, slots=16)
    # Held, caller-sized, threads-preferred and candidate-less layouts are as on any Julia.
    @test layout(128, 64, 64; held=4, held_slots=4) == (locals=8, workers=16, slots=4)
    @test layout(128, 64, 64; held=2, held_slots=4, caller=true) == (locals=8, workers=2, slots=4)
    @test layout(128, 64, 64; route=false) == (locals=64, workers=64, slots=1)
    @test layout(128, 64, 0) == (locals=64, workers=0, slots=1)
    @test layout(6, 64, 64) == (locals=6, workers=0, slots=1)
end

@testset "a pool starts only for workers that will find a queued sample" begin
    @test SC._joinable_workers(100, 1.0, 15.0, 8, 7) == 7      # 70 left when ready, allowing for contention
    @test SC._joinable_workers(45, 1.0, 15.0, 8, 7) == 2       # 15 left: two workers' worth
    @test SC._joinable_workers(30, 1.0, 15.0, 8, 7) == 0       # drained as the pool is ready
    @test SC._joinable_workers(10, 1.0, 0.0, 8, 7) == 2        # a warm pool takes what is queued
end

@testset "a check after one sample counts every sample in flight" begin
    d = SC._EarnedDispatch(collect(1:20), 4; first_check=1)
    sleep(0.5)                                             # one sample took 0.5 s
    d.done[] = 1
    take!(d.jobs)
    seen = Ref{Any}(nothing)
    SC._earned_step!(d, (rem, rate) -> (seen[] = (rem, rate); false))
    @test seen[][2] > 3.0                                  # 4 in flight: about 8/s, not 2/s
    # 19 queued drain in about 2.4 s, before a 3 s start: no worker could join.
    @test SC._joinable_workers(seen[]..., 3.0, 4, 4) == 0
end

@testset "a cold pool started at once covers every sample queued behind the coordinator" begin
    @test SC._workers_at_once(128, 8, 15.0, 8, 7) == 7      # capped by the pool
    @test SC._workers_at_once(64, 8, 15.0, 1, 64) == 56     # trx50 Mars: 40 left 8 samples for a second wave
    @test SC._workers_at_once(24, 8, 15.0, 8, 7) == 2       # 16 queued, 8 per worker
    @test SC._workers_at_once(8, 8, 15.0, 8, 7) == 0        # the coordinator takes every sample
    @test SC._workers_at_once(128, 8, 0.0, 8, 7) == 0       # warm: the static runner starts it
end

@testset "a failed pool restores the coordinator's layout width" begin
    d = SC._EarnedDispatch(collect(1:20), 8; join_cap=1)
    d.allowed_locals[] = 0          # as the start-at-once branch leaves it
    d.workers_open[] = false        # the runner was unreadable before any feeder opened
    SC._pool_failed!(d, ErrorException("worker lost before the join"))
    @test d.allowed_locals[] == 8
    @test d.phase === :final
end

@testset "the threads' rate is refreshed while a pool that began on threads is starting" begin
    d = SC._EarnedDispatch(collect(1:20), 4)
    d.phase = :starting
    sleep(0.2)
    d.done[] = 4
    SC._earned_step!(d, (_, _) -> error("not asked while starting"))
    @test d.phase === :starting
    @test d.threads_rate > 0.0    # the compare phase needs it
end

@testset "a hybrid pool's slots are charged as cores, its processes as memory" begin
    T > 1 || return
    f = PP.OuterRouteFeatures(category="montecarlo", montecarlo_samples=128, density_family="gram_point",
                              n_sats=8, gram_lock_bound=false)
    tuning = PP.OuterRouteTuning(memory_aware=true, mixed_dispatch=true)
    withenv("SPACEAGORA_PERF_WORKER_MEMORY_GB" => "4", "SPACEAGORA_GRAM_SAT_MEMORY_MB" => "100",
            "SPACEAGORA_MEMORY_AVAILABLE_GB" => "1000") do
        PP.with_forced_plan(cores=24, memory_gb=60.0) do
            # Two processes of 8 slots take 16 of 24 cores; their memory is two
            # footprints plus 14 more working sets, which leaves room for locals.
            @test PP.mixed_local_slots(f, tuning, 2; slots_per_worker=8) == min(T - 1, 8)
            # Counted as 16 processes the same pool would not fit: this was the
            # coordinator dropping to no local slot.
            @test PP.mixed_local_slots(f, tuning, 16) == 0
            @test PP.mixed_local_slots(f, tuning, 2; slots_per_worker=16) == 0   # no cores left
        end
    end
end

@testset "the earn check starts no pool the campaign would outlast" begin
    T > 1 || return
    saved = (SC._POOL_RENT_S[], SC._POOL_STARTUP_S[])
    SC._POOL_RENT_S[] = 1.0e6              # earned by rent alone
    SC._POOL_STARTUP_S[] = 1.0e3           # but the queue empties in well under 1000 s
    pool = SC.campaign_process_pool()
    before = copy(pool.workers)
    try
        features = SC.campaign_route_features(samples=40, density_family="exponential", mission_time_s=1000.0)
        tuning = PP.OuterRouteTuning(process_max_workers=4)
        r = SC._dispatch_earned(x -> (sleep(0.02); x), collect(1:40), min(4, T), 4, features, tuning;
                                fail_fast=false)
        @test [s.value for s in r.samples] == 1:40
        @test r.route !== :process
        @test pool.workers == before
        @test SC._POOL_RENT_S[] >= 1.0e6      # a start would have reset the rent
    finally
        SC._POOL_RENT_S[], SC._POOL_STARTUP_S[] = saved
    end
end

# Native GRAM point density serializes on the process lock, so it is the workload
# whose route is the process route.
process_features(samples=128) = SC.campaign_route_features(
    samples=samples, n_sats=8, density_family="gram_point", mission_time_s=20000.0)

@testset "the router layout is the layout its campaign and an early start both use" begin
    T > 1 || return
    f = process_features()
    tuning = SC._campaign_route_tuning()
    cold = SC._router_layout(128, f, tuning, 0, 1, false)
    @test cold.route === :process
    @test cold.serialized
    @test (cold.locals, cold.workers, cold.slots) ==
          let cap = PP.process_memory_cap(f, tuning),
              bound = cap < tuning.process_max_workers,
              c = SC._campaign_layout(128, T, tuning.process_max_workers, true, 0, 1, false;
                                      serialized=true, memory_workers=bound ? cap : typemax(Int))
              (c.locals, c.workers, c.slots)
          end
    held = SC._router_layout(128, f, tuning, 3, 2, false)   # a held pool is used as it is
    @test held.slots == 2
end

@testset "a low process_max_workers is the caller's cap, not a memory bound" begin
    f = process_features()
    base = SC._campaign_route_tuning()
    with(; kw...) = PP.OuterRouteTuning(; NamedTuple{fieldnames(PP.OuterRouteTuning)}(
        ntuple(i -> getfield(base, i), fieldcount(PP.OuterRouteTuning)))..., kw...)
    # The withheld process route of `_monte_carlo_tuning`: no pool, as on main.
    one = SC._router_layout(128, f, with(process_max_workers=1, memory_aware=false), 0, 1, false)
    @test one.workers < SC._min_pool_workers(SC.campaign_process_pool(), one.slots)
    four = SC._router_layout(128, f, with(process_max_workers=4, memory_aware=false), 0, 1, false)
    @test (four.workers, four.slots) == (4, 1)
end

# The memory cap and the caller's limit each bind alone, both bind, are equal, or
# neither binds. When memory binds the pool keeps the allowed concurrency (cores
# or caller's limit) as hybrid workers; a caller's limit stays the number of concurrent samples, even when
# memory allows exactly that many.
@testset "the layout tells a memory bound from a caller's limit that equals it" begin
    T > 1 || return
    f = process_features(18)
    # No per-spacecraft term, so the coordinator-level cap that the tuning's
    # default once folded in equals the workload's memory cap (the measured case).
    # Fixed: by default the estimate is this process's resident set, which moves
    # between the test's own reads of it and shifts the available memory's rounding.
    per = 2 << 30
    layout(; limit, memory_workers) = withenv(
        "SPACEAGORA_PERF_WORKER_MEMORY_GB" => "2",
        "SPACEAGORA_CORE_BUDGET" => "12",
        "SPACEAGORA_MEMORY_BUDGET_GB" => "1048576",
        "SPACEAGORA_GRAM_SAT_MEMORY_MB" => "0",
        "SPACEAGORA_MEMORY_AVAILABLE_GB" => string((memory_workers + 0.5) * per / (1 << 30))) do
        PP.refresh_machine_topology!()
        # Built under the environment above, so an unset limit is the default one.
        tuning = PP.OuterRouteTuning(; memory_aware=true,
                                     (limit === nothing ? (;) : (process_max_workers=limit,))...)
        @test PP.process_memory_cap(f, tuning) == memory_workers
        r = SC._router_layout(18, f, tuning, 0, 1, false)
        @test r.route === :process
        (r.workers, r.slots)
    end
    # Workers x slots is the number of concurrent samples; how it splits into
    # workers and slots is the earn rule's choice, so only its product and the
    # memory limit on workers are fixed.
    try
        # Memory binds alone: 6 processes fit, the cores allow 12 samples.
        w, s = layout(limit=nothing, memory_workers=6)
        @test w <= 6 && w * s == 12
        # The caller binds alone: a limit of 4 is 4 concurrent samples.
        w, s = layout(limit=4, memory_workers=100)
        @test w * s == 4
        # Equal: a caller's limit of 6 is not a memory bound, so memory does
        # not raise it to the cores.
        w, s = layout(limit=6, memory_workers=6)
        @test w * s == 6
        # Both bind, memory tighter: 6 processes hold the caller's 8 samples,
        # not the cores' 12.
        w, s = layout(limit=8, memory_workers=6)
        @test w <= 6 && w * s == 8
        # Neither binds: the cores' 12.
        w, s = layout(limit=nothing, memory_workers=100)
        @test w * s == 12
    finally
        PP.refresh_machine_topology!()
    end
end

@testset "an early pool start does nothing a campaign would not do" begin
    pool = SC.campaign_process_pool()
    before = (copy(pool.workers), SC._EARLY_POOL_START[])
    # Threads-preferred: too few samples of analytic density for the process route.
    @test SC.start_campaign_pool(SC.campaign_route_features(
        samples=8, density_family="exponential", mission_time_s=1000.0, gram_lock_bound=false)) === nothing
    @test SC.start_campaign_pool(process_features(0)) === nothing   # no sample count
    if T > 1
        # Caller-sized: the router never adds workers to it.
        lock(() -> (pool.caller_sized = true), pool.lock)
        try
            @test SC.start_campaign_pool(process_features()) === nothing
        finally
            lock(() -> (pool.caller_sized = false), pool.lock)
        end
        # Held: a pool that already has workers is used as it is.
        lock(() -> push!(pool.workers, typemax(Int)), pool.lock)
        try
            @test SC.start_campaign_pool(process_features()) === nothing
        finally
            lock(() -> pop!(pool.workers), pool.lock)
        end
        # Forced plan replaces the decision.
        @test PP.with_forced_plan(campaign="threads@w2") do
            SC.start_campaign_pool(process_features())
        end === nothing
    end
    @test (pool.workers, SC._EARLY_POOL_START[]) == before
end

@testset "a campaign waits for a pending early pool start" begin
    done = Ref(false)
    SC._EARLY_POOL_START[] = Threads.@spawn (sleep(0.5); done[] = true)
    r = SC.run_monte_carlo(x -> 2x, 1:4)
    @test done[]                              # the campaign did not run ahead of the start
    @test SC._EARLY_POOL_START[] === nothing
    @test [s.value for s in r.samples] == 2 .* (1:4)
    # A failed start warns and the campaign goes on.
    SC._EARLY_POOL_START[] = Threads.@spawn error("start failed")
    r = @test_logs (:warn, r"early process pool start failed") match_mode=:any SC.run_monte_carlo(x -> x, 1:4)
    @test length(r.samples) == 4
end

@testset "the coordinator keeps one sample beside a pool the router sized on a process route" begin
    @test SC._joined_locals(8, :process, false) == 1
    @test SC._joined_locals(8, :process, true) == 8      # a caller's pool is used as it is
    @test SC._joined_locals(8, :threads, false) == 8
    @test SC._joined_locals(1, :process, false) == 1
    d = SC._EarnedDispatch(collect(1:4), 8; join_cap=1)
    @test (d.locals, d.join_cap, d.allowed_locals[]) == (8, 1, 8)   # the start width holds until the join
end

@testset "a warm pool leaves the coordinator its layout's samples unless every core is in use" begin
    T > 1 || return
    f = SC.campaign_route_features(samples=128, n_sats=1, density_family="exponential",
                                   mission_time_s=1000.0, gram_lock_bound=false)
    tuning = PP.OuterRouteTuning(mixed_dispatch=true, memory_aware=false)
    budget = PP.usable_core_budget()
    @test SC._warm_local_slots(1, f, tuning, budget, 1) == 0                 # a hand-set 64x1 or 8x8
    @test SC._warm_local_slots(1, f, tuning, max(1, budget - 3), 1) == 1     # the joined share beside it
    @test SC._warm_local_slots(1, f, tuning, 1, 1) <= 1                      # never above the joined share
    lock_bound = SC.campaign_route_features(samples=128, n_sats=8, density_family="gram_point",
                                            mission_time_s=1000.0)
    @test SC._warm_local_slots(8, lock_bound, tuning, 1, 1) <= 1             # lock-bound: one
end

@testset "a forced campaign plan replaces the decision" begin
    r = PP.with_forced_plan(campaign="threads@w1") do
        SC.run_monte_carlo(x -> x, 1:6)
    end
    @test r.threads == 1
    @test_throws ArgumentError PP.with_forced_plan(campaign="pool@3") do
        SC.run_monte_carlo(x -> x, 1:6)
    end
end

# A hang regresses to a timeout instead of stalling the suite.
finishes(tasks; seconds=30.0) = timedwait(() -> all(istaskdone, tasks), seconds) === :ok

@testset "a fail-fast stop releases the parked threads" begin
    d = SC._EarnedDispatch(collect(1:50), 2)
    d.allowed_locals[] = 0                      # the pool took every core
    run = SC._make_dispatch_runner(x -> x)
    tasks = [Threads.@spawn SC._earned_consume!(d, run, :local, k, true, () -> nothing) for k in 1:2]
    sleep(0.1)
    SC._stop!(d)
    @test finishes(tasks)
end

@testset "a feeder whose remote call throws hands its samples to the threads" begin
    n = 20
    d = SC._EarnedDispatch(collect(1:n), 2)
    d.allowed_locals[] = 0
    d.live_feeders[] = 1
    local_run = SC._make_dispatch_runner(x -> 2x)
    broken = (_, _) -> throw(ErrorException("worker died"))
    feeder = Threads.@spawn SC._earned_consume!(d, broken, :worker, 1, false, () -> nothing;
                                                fallback=local_run)
    locals = [Threads.@spawn SC._earned_consume!(d, local_run, :local, k, false, () -> nothing) for k in 1:2]
    @test finishes([feeder; locals])
    @test [s.value for s in d.samples] == 2 .* (1:n)
    @test !d.workers_open[]
    @test d.allowed_locals[] == d.locals
    @test !d.kept
end

# Parked coordinator tasks wait on a signal, so a missed one shows as a timeout here.
function parked_locals(d, n; fail_fast=false)
    run = SC._make_dispatch_runner(x -> 2x)
    tasks = [Threads.@spawn SC._earned_consume!(d, run, :local, k, fail_fast, () -> nothing) for k in 1:n]
    sleep(0.1)
    return tasks
end

@testset "parked threads wake when the allowed count is raised" begin
    d = SC._EarnedDispatch(collect(1:6), 2)
    d.allowed_locals[] = 0
    tasks = parked_locals(d, 2)
    @test !any(istaskdone, tasks) && all(isnothing, d.samples)
    SC._set_allowed_locals!(d, 1)
    @test timedwait(() -> !any(isnothing, d.samples), 30.0) === :ok   # ordinal 1 drains the queue
    @test finishes(tasks)
    @test [s.value for s in d.samples] == 2 .* (1:6)
end

@testset "parked threads end when another consumer drains the queue" begin
    d = SC._EarnedDispatch(collect(1:6), 2)
    d.allowed_locals[] = 0
    d.live_feeders[] = 1
    tasks = parked_locals(d, 2)
    feeder = Threads.@spawn SC._earned_consume!(d, SC._make_dispatch_runner(x -> 2x), :worker, 1, false, () -> nothing)
    @test finishes([feeder; tasks])
    @test [s.value for s in d.samples] == 2 .* (1:6)
end

@testset "parked threads take the queue when the last feeder returns with samples queued" begin
    d = SC._EarnedDispatch(collect(1:6), 2)
    d.allowed_locals[] = 0
    d.live_feeders[] = 1
    d.workers_open[] = false                    # the feeder returns at once
    tasks = parked_locals(d, 2)
    feeder = Threads.@spawn SC._earned_consume!(d, SC._make_dispatch_runner(x -> 2x), :worker, 1, false, () -> nothing)
    @test finishes([feeder; tasks])
    @test [s.value for s in d.samples] == 2 .* (1:6)
end

@testset "feeders share the caller's thread when the coordinator runs no sample" begin
    d = SC._EarnedDispatch(collect(1:40), 2)
    d.allowed_locals[] = 0
    threads = zeros(Int, 40)
    run = (index, seed) -> (sleep(0.001); threads[index] = Threads.threadid(); SC._make_dispatch_runner(x -> 2x)(index, seed))
    caller = fetch(Threads.@spawn begin
        SC._start_feeders!(d, run, run, 1:8, false, () -> nothing)
        finishes(d.pool_tasks)
        Threads.threadid()
    end)
    @test [s.value for s in d.samples] == 2 .* (1:40)
    @test unique(threads) == [caller]
end

@testset "feeders go on while a coordinator sample holds the thread they started from" begin
    Threads.nthreads() > 1 || return
    d = SC._EarnedDispatch(collect(1:40), 2)
    d.allowed_locals[] = 1                      # the joined share beside the pool
    run = (index, seed) -> (sleep(0.001); SC._make_dispatch_runner(x -> 2x)(index, seed))
    drained = fetch(Threads.@spawn begin
        SC._start_feeders!(d, run, run, 1:8, false, () -> nothing)
        t0 = time()
        while d.done[] < 40 && time() - t0 < 20.0    # a sample that never yields
            ccall(:jl_cpu_pause, Cvoid, ()); GC.safepoint()
        end
        d.done[] == 40
    end)
    @test drained
    @test finishes(d.pool_tasks)
end

@testset "a join that throws restores the coordinator's layout width" begin
    d = SC._EarnedDispatch(collect(1:6), 2)
    d.allowed_locals[] = 0
    tasks = parked_locals(d, 2)
    @test_logs (:warn, r"process-pool worker failed") SC._earned_join!(d, x -> 2x, "not a worker count")
    @test finishes(tasks)
    @test [s.value for s in d.samples] == 2 .* (1:6)
    @test d.phase === :final
end

@testset "a sample error from a feeder is a sample failure, not a pool failure" begin
    d = SC._EarnedDispatch(collect(1:4), 1)
    d.live_feeders[] = 1
    failing = SC._make_dispatch_runner(_ -> error("bad sample"))
    feeder = Threads.@spawn SC._earned_consume!(d, failing, :worker, 1, true, () -> nothing)
    @test finishes([feeder])
    @test d.workers_open[]
    @test d.stop[]
    @test !d.samples[1].success
end

@testset "a campaign says once when its pool uses more cores than Julia has threads" begin
    @test_logs (:info, r"will use 16 cores, more than Julia's 4 threads.*SPACEAGORA_PERF_PROCS") SC._note_pool_cores(16, 4)
    @test_logs SC._note_pool_cores(4, 4)       # as many cores as threads: nothing to say
    @test_logs SC._note_pool_cores(0, 4)       # no pool
end

end # module
