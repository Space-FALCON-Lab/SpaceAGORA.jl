using Test
using SpaceAGORA

include(joinpath(@__DIR__, "..", "..", "helpers", "withenv_plan.jl"))
# An outer split caps an inherited inner thread budget; it does not obey it.
#
# `SPACEAGORA_INNER_THREAD_BUDGET` used to outrank the split's own share
# outright, on the reasoning that an explicit user budget always wins. That is
# the wrong way round when the inherited value is the WIDER of the two: it was
# written by something that did not know how many samples would run beside
# each other, and the split is the only thing that does. Honoring a whole-pool
# budget under a W-wide split hands each of W concurrent samples the whole
# pool -- the overstatement `with_outer_split_share` is documented to prevent --
# and nothing downstream can see it, because the route and the width are both
# still right.
#
# Measured on this repo's 24-logical-core workstation, mcgrid_8sat_16mc at
# 32 threads with 16 samples (R6, warm store, idle box): 1.57 s per campaign
# and 43.9 GB summed sample allocation with the share declared, against 2.50 s
# and 69.9 GB with an inherited budget of 32 honored -- 1.59x on both, with
# policy_threads_enabled_total 0 against 874.
#
# A NARROWER inherited budget still wins: lowering concurrency is always safe.

const SCampCap = SpaceAGORA.SimulationCampaigns
const PPolCap = SpaceAGORA.SimulationModel.ParallelPolicy

@testset "capped_inner_thread_budget caps a wider inherited budget" begin
    withenv("SPACEAGORA_INNER_THREAD_BUDGET" => nothing) do
        # Nothing inherited: the split declares its own share.
        @test SCampCap.capped_inner_thread_budget(4) == 4
        @test SCampCap.capped_inner_thread_budget(0) == 1
    end
    # Wider than the share: capped to the share. This is the regression.
    withenv("SPACEAGORA_INNER_THREAD_BUDGET" => "32") do
        @test SCampCap.capped_inner_thread_budget(2) == 2
        @test SCampCap.capped_inner_thread_budget(31) == 31
    end
    # At or below the share: left alone, so an explicit narrower budget stands.
    withenv("SPACEAGORA_INNER_THREAD_BUDGET" => "2") do
        @test SCampCap.capped_inner_thread_budget(8) === nothing
        @test SCampCap.capped_inner_thread_budget(2) === nothing
    end
    # Non-positive is how the policy layer spells "the whole pool", so it is
    # the widest value there is and must be capped like any other.
    withenv("SPACEAGORA_INNER_THREAD_BUDGET" => "0") do
        @test SCampCap.capped_inner_thread_budget(3) == 3
    end
    # Unparseable: the split declines to rewrite a setting it cannot read,
    # rather than silently discarding what the caller asked for.
    withenv("SPACEAGORA_INNER_THREAD_BUDGET" => "wide") do
        @test SCampCap.capped_inner_thread_budget(3) === nothing
    end
end

@testset "an outer split caps a wider inherited budget" begin
    n = Base.Threads.nthreads()
    withenv_plan("SPACEAGORA_INNER_THREAD_BUDGET" => string(max(2, 4 * n))) do
        view = SCampCap.with_outer_split_share(SCampCap.split_share(8)) do
            (outer = PPolCap.outer_parallel_active(), budget = PPolCap.effective_inner_thread_budget())
        end
        @test view.outer
        # Pre-fix every concurrent sample stayed on the inherited whole-pool budget.
        @test view.budget == max(1, fld(n, 8))
    end
end

@testset "a nested split keeps the narrower budget of the splits around it" begin
    withenv("SPACEAGORA_INNER_THREAD_BUDGET" => nothing) do
        budget = SCampCap.with_outer_split_share(2) do
            SCampCap.with_outer_split_share(8) do
                PPolCap.effective_inner_thread_budget()
            end
        end
        @test budget == min(2, Base.Threads.nthreads())
    end
end

@testset "a threaded split's samples never see more than their share" begin
    n = Base.Threads.nthreads()
    if n < 2
        @test_skip "needs julia --threads>=2 to exercise the threaded split"
    else
        probe = seed -> PPolCap.effective_inner_thread_budget()
        share = max(1, fld(n, 2))
        # An inherited budget wider than the split can afford. Pre-fix every
        # sample resolved to `n`; post-fix none exceeds its share.
        withenv_plan("SPACEAGORA_INNER_THREAD_BUDGET" => string(4 * n)) do
            r = SCampCap.run_monte_carlo(probe, SCampCap.MonteCarloSpec(seeds = 1:4, threads = 2))
            @test all(s -> s.value == share, r.samples)
            # Scoped to the dispatch: what the caller set is restored.
            @test ENV["SPACEAGORA_INNER_THREAD_BUDGET"] == string(4 * n)
        end
        # A narrower inherited budget is still honored.
        withenv_plan("SPACEAGORA_INNER_THREAD_BUDGET" => "1") do
            r = SCampCap.run_monte_carlo(probe, SCampCap.MonteCarloSpec(seeds = 1:4, threads = 2))
            @test all(s -> s.value == 1, r.samples)
        end
    end
end

@testset "the adaptive route's samples never see more than their share" begin
    n = Base.Threads.nthreads()
    if n < 2
        @test_skip "needs julia --threads>=2 to exercise the adaptive split"
    else
        PPro = SpaceAGORA.ParallelProfiles
        features = PPro.OuterRouteFeatures(
            category = "montecarlo", n_sats = 8, mission_time_s = 3600.0,
            harmonics_degree = 50, density_family = "exponential",
            dynamic_effector_count = 2, montecarlo_samples = 8,
        )
        probe = seed -> (budget = PPolCap.effective_inner_thread_budget(),
                         outer = PPolCap.outer_parallel_active())
        withenv_plan(# One process worker withdraws the process route, so this
                # exercises the threads route the collapse was observed on.
                "SPACEAGORA_PERF_PROCS" => "1", "SPACEAGORA_INNER_THREAD_BUDGET" => string(4 * n)) do
            r = SCampCap.run_monte_carlo(probe, collect(1:8); route_features = features)
            @test all(s -> s.value.outer, r.samples)
            # Whatever width the router picked, no sample may claim more than
            # the pool divided by the number of samples running beside it.
            width = max(1, r.route === :process ? max(1, r.local_slots) : r.threads)
            @test all(s -> s.value.budget <= max(1, fld(n, width)), r.samples)
            @test all(s -> s.value.budget < 4 * n, r.samples)
        end
    end
end

@testset "the inner budget never exceeds the physical cores" begin
    PP = SpaceAGORA.ParallelProfiles
    saved = PP._TOPOLOGY_CACHE[]
    try
        # An SMT machine started with more threads than it has cores.
        PP._TOPOLOGY_CACHE[] = merge(PP.machine_topology(), (physical_cores = 2,))
        @test Base.Threads.nthreads() > 2
        withenv("SPACEAGORA_INNER_THREAD_BUDGET" => nothing, "SPACEAGORA_AUTO_THREAD_MIN_BUDGET" => "2") do
            @test PPolCap.effective_inner_thread_budget() == 2
        end
        withenv("SPACEAGORA_INNER_THREAD_BUDGET" => string(Base.Threads.nthreads()),
                "SPACEAGORA_AUTO_THREAD_MIN_BUDGET" => "2") do
            @test PPolCap.effective_inner_thread_budget() == 2
        end
        # Never below the policy's threading floor: a 2-core machine at -t 4
        # keeps its 4 threads instead of losing inner threading.
        withenv("SPACEAGORA_INNER_THREAD_BUDGET" => nothing, "SPACEAGORA_AUTO_THREAD_MIN_BUDGET" => "4") do
            @test PPolCap.effective_inner_thread_budget() == min(4, Base.Threads.nthreads())
        end
    finally
        PP._TOPOLOGY_CACHE[] = saved
    end
end

@testset "an automatic inner budget stays on one socket" begin
    PP = SpaceAGORA.ParallelProfiles
    n = Base.Threads.nthreads()
    if n < 4
        @test_skip "needs julia --threads>=4"
    else
        saved = PP._TOPOLOGY_CACHE[]
        try
            # Two sockets of n/2 cores: the whole pool is physical, one socket is half.
            half = n ÷ 2
            two = merge(PP.machine_topology(), (physical_cores = n, sockets = 2, physical_cores_per_socket = half))
            one = merge(two, (sockets = 1, physical_cores_per_socket = n))
            floor1 = "SPACEAGORA_AUTO_THREAD_MIN_BUDGET" => "1"
            PP._TOPOLOGY_CACHE[] = two
            withenv("SPACEAGORA_INNER_THREAD_BUDGET" => nothing, floor1) do
                @test PPolCap.effective_inner_thread_budget() == half
            end
            withenv("SPACEAGORA_INNER_THREAD_BUDGET" => string(n), floor1) do
                @test PPolCap.effective_inner_thread_budget() == n
            end
            withenv("SPACEAGORA_INNER_THREAD_BUDGET" => string(half + 1), floor1) do
                @test PPolCap.effective_inner_thread_budget() == half + 1
            end
            PP._TOPOLOGY_CACHE[] = one
            withenv("SPACEAGORA_INNER_THREAD_BUDGET" => nothing, floor1) do
                @test PPolCap.effective_inner_thread_budget() == n
            end
        finally
            PP._TOPOLOGY_CACHE[] = saved
        end
    end
end
