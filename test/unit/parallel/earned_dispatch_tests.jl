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
        features = SC.campaign_route_features(samples=16, density_family="exponential", mission_time_s=1000.0)
        r = withenv("SPACEAGORA_PERF_HARDWARE_CLASS" => "large") do
            SC._run_campaign_adaptive(x -> x, 1:16; fail_fast=false, features=features, tuning=tuning)
        end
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
    @test SC._starts_on_warm_pool(:process, 8, 0.0)
    @test !SC._starts_on_warm_pool(:process, 8, 2.5)      # cold pool: threads first
    @test !SC._starts_on_warm_pool(:threads, 8, 0.0)      # threads preferred
    @test !SC._starts_on_warm_pool(:process, 1, 0.0)      # no second worker
    # Native GRAM point density is routed to processes by the rule itself.
    gram = PP.OuterRouteFeatures(category="montecarlo", montecarlo_samples=64, density_family="gram_point")
    route = PP.default_outer_route(gram; machine_class=:small)
    @test route === :process
    @test SC._starts_on_warm_pool(route, 8, 0.0)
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
    d.stop[] = true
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

end # module
