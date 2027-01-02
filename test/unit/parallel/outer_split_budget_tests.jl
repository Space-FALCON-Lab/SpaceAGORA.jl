using Test
using SpaceAGORA

include(joinpath(@__DIR__, "..", "..", "helpers", "withenv_plan.jl"))
# A threaded outer split must tell each concurrent sample its share of the
# thread pool. Left unset, a sample resolves its inner budget to the WHOLE pool
# and, under the V2 static width rule, threads its callbacks at that width
# beside every sibling doing the same. Measured on B15 mcgrid_16sat_8mc at
# 12 threads, 8 concurrent samples: 10.33 s/sample with the pool advertised,
# 3.07 s with the share advertised. These tests pin the advertisement and
# that it reaches only the samples of the split.

const PPol = SpaceAGORA.SimulationModel.ParallelPolicy
const SCamp = SpaceAGORA.SimulationCampaigns

# What a sample sees inside an outer split of `workers` samples.
split_view(workers) = SCamp.with_outer_split_share(SCamp.split_share(workers)) do
    (outer = PPol.outer_parallel_active(), budget = PPol.effective_inner_thread_budget())
end

@testset "an outer split advertises the per-sample share" begin
    n = Base.Threads.nthreads()
    withenv_plan("SPACEAGORA_INNER_THREAD_BUDGET" => nothing) do
        view = split_view(8)
        @test view.outer
        @test view.budget == max(1, fld(n, 8))
        # The share is never zero, however wide the split.
        @test split_view(10_000).budget == 1
        # The split is scoped to the call, not written to the environment.
        @test !haskey(ENV, "SPACEAGORA_OUTER_PARALLEL_ACTIVE")
        @test !haskey(ENV, "SPACEAGORA_INNER_THREAD_BUDGET")
        @test !PPol.outer_parallel_active()
    end
    # An explicit user budget wins only where it is the NARROWER of the two:
    # the split may lower an inherited budget but never raise itself to it.
    # See outer_split_budget_cap_tests.jl for the regression this guards.
    narrow = max(1, fld(n, 8))
    withenv("SPACEAGORA_INNER_THREAD_BUDGET" => string(narrow)) do
        view = split_view(8)
        @test view.outer
        @test view.budget == narrow
    end
end

@testset "a run beside a split does not see it" begin
    started = Channel{Nothing}(1)
    release = Channel{Nothing}(1)
    inside = Threads.@spawn SCamp.with_outer_split_share(1) do
        put!(started, nothing)
        take!(release)
        PPol.outer_parallel_active()
    end
    take!(started)
    outside = fetch(Threads.@spawn PPol.outer_parallel_active())
    put!(release, nothing)
    @test fetch(inside)
    @test !outside
end

@testset "samples on a multi-thread pool worker see their share of its threads" begin
    n = Base.Threads.nthreads()
    probe = (_index, _seed) -> (budget = PPol.effective_inner_thread_budget(), outer = PPol.outer_parallel_active())
    withenv_plan("SPACEAGORA_INNER_THREAD_BUDGET" => nothing) do
        for running in (1, 2, n)
            # What the worker calls for each sample it runs beside `running - 1` others.
            view = SCamp._spawn_on_worker(probe, running)(1, 1)
            @test view.outer
            @test view.budget == max(1, fld(n, running))
        end
        @test !PPol.outer_parallel_active()
        # A dispatch with this process as its one worker of `n` slots: the samples it
        # holds at once divide its threads, not the slots they leave empty.
        for samples in unique((1, 2, n, 2n))
            views = SCamp._run_monte_carlo_process(_ -> PPol.effective_inner_thread_budget(), collect(1:samples),
                                                   SCamp.MonteCarloSpec(seeds=collect(1:samples)), [1]; slots_per_worker=n)
            @test all(v -> v.value == max(1, fld(n, samples)), views)
        end
    end
    @test SCamp._samples_per_worker.([1, 4, 5, 8, 9], 2, 4) == [1, 2, 3, 4, 4]
    # A narrower budget set by hand still wins.
    withenv_plan("SPACEAGORA_INNER_THREAD_BUDGET" => "1") do
        @test SCamp._spawn_on_worker(probe, 1)(1, 1).budget == 1
    end
end

@testset "run_monte_carlo(threads=N) samples see fld(nthreads, N)" begin
    n = Base.Threads.nthreads()
    probe = seed -> (budget = PPol.effective_inner_thread_budget(),
                     outer  = PPol.outer_parallel_active())
    withenv_plan("SPACEAGORA_INNER_THREAD_BUDGET" => nothing) do
        # Serial: no split, no advertisement.
        r1 = SCamp.run_monte_carlo(probe, SCamp.MonteCarloSpec(seeds = [1], threads = 1))
        @test r1.samples[1].value.outer == false
        @test r1.samples[1].value.budget == n
        if n >= 2
            r2 = SCamp.run_monte_carlo(probe, SCamp.MonteCarloSpec(seeds = 1:4, threads = 2))
            for s in r2.samples
                @test s.value.outer == true
                @test s.value.budget == max(1, fld(n, 2))
            end
            # The advertisement is scoped to the dispatch, not leaked.
            @test !haskey(ENV, "SPACEAGORA_INNER_THREAD_BUDGET")
            @test PPol.outer_parallel_active() == false
        else
            @test_skip "needs julia --threads>=2 to exercise the threaded split"
        end
    end
end
