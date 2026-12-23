module RegionRunnerTests

using Test
using SpaceAGORA
using SpaceAGORA.SimulationModel
include(joinpath(@__DIR__, "..", "..", "helpers", "withenv_plan.jl"))

# The callback sites (control ticks, thermal, density) size a threaded region
# from the per-item work they measured, in place of the item thresholds, the
# minimum budgets and the nested-split gate they used before. These tests give
# the model synthetic work and start-and-join costs, so what they pin does not
# depend on the machine running them.

const PP = SpaceAGORA.SimulationModel.ParallelPolicy
const CB = SpaceAGORA.SimulationModel.SimulationCallbacks

# Budget 7 on a start-and-join cost of 10, 20 and 30 microseconds at widths 2, 4
# and 7, warm or idle.
const BUDGET = 7
PP._width_cost_cache[BUDGET] =
    PP.WidthCost([2, 4, 7], [10e3, 20e3, 30e3], [10e3, 20e3, 30e3], 200_000)

# An `ItemWork` that has seen `PP.ITEM_WORK_WARMUP + PP.ITEM_WORK_SAMPLES` regions
# of `items` items of `item_ns` each, the first of `heaviest_ns`.
function measured_work(item_ns; items=4, heaviest_ns=item_ns)
    work = PP.ItemWork()
    for _ in 1:(PP.ITEM_WORK_WARMUP + PP.ITEM_WORK_SAMPLES)
        scratch = PP.item_ns_scratch!(work, items)
        fill!(scratch, item_ns)
        scratch[1] = heaviest_ns
        PP.record_item_work!(work, items)
    end
    return work
end

const ENV7 = SpaceAGORA.SimulationModel.PolicyDecisionEnvConfig(BUDGET, false, 4, 16, 4, 16, true, true)

decide(items, work; env=ENV7, kwargs...) = PP.thread_policy_decision(
    items, env; mode=:auto, threshold=8, source=:thermal_callback, work, kwargs...)

# The pool of a source is made on first use, and its workers cannot call a
# closure defined after that. Each region test that threads uses a source of its own.
@testset "a region runs each item once at any width, with the same results" begin
    n = 12
    function run_at(width)
        site = PP.RegionSite()
        for _ in 1:(PP.ITEM_WORK_WARMUP + PP.ITEM_WORK_SAMPLES)           # measure
            CB._run_region!(identity, nothing, :region_width_test, site, (modeled=false, use_threads=false,
                allotment=1, budget=BUDGET), n)
        end
        @test PP.item_work_ready(site.work)
        PP.decide!(PP.width_trial!(site, n, BUDGET), width)
        out, runs = zeros(n), zeros(Int, n)
        used = CB._run_region!(nothing, :region_width_test, site, (modeled=true, use_threads=true,
                allotment=2, budget=BUDGET), n) do i
            runs[i] += 1
            out[i] = sin(i) * exp(-i / 7)
        end
        @test used == width
        @test all(==(1), runs)
        return out
    end
    widths = filter(<=(Threads.nthreads()), [1, 2, 4])
    reference = run_at(1)
    for width in widths
        @test run_at(width) == reference                                  # bit-identical
    end
end

@testset "a region that has not measured its work times each item, on any width" begin
    n = 9
    for width in filter(<=(Threads.nthreads()), [1, 2])
        site = PP.RegionSite()
        runs = zeros(Int, n)
        for _ in 1:(PP.ITEM_WORK_WARMUP + PP.ITEM_WORK_SAMPLES)
            CB._run_region!(nothing, :region_width_timing_test, site, (modeled=false, use_threads=width > 1,
                    allotment=width, budget=BUDGET), n) do i
                runs[i] += 1
            end
        end
        @test PP.item_work_ready(site.work)
        @test all(==(PP.ITEM_WORK_WARMUP + PP.ITEM_WORK_SAMPLES), runs)
    end
    # Outside a run there is nothing to measure, and the shared stand-in stays untouched.
    CB._run_region!(nothing, :region_width_test, PP.NO_REGION_SITE, (modeled=false, use_threads=false,
            allotment=1, budget=1), n) do i
        nothing
    end
    @test PP.NO_ITEM_WORK.seen == 0
    @test CB._region_site(nothing, :region_width_test) === PP.NO_REGION_SITE
end

# Items that queue on a lock: each holds it for `ns` nanoseconds of spinning.
function hold(l::ReentrantLock, ns::Int)
    lock(l)
    try
        t0 = time_ns()
        while time_ns() - t0 < ns
        end
    finally
        unlock(l)
    end
    return nothing
end

# Runs regions of `n` items, each holding `lock_of(i)` for 300 us, until the
# site's trial first decides, and returns its decision with the seconds per
# width it measured (a later re-check discards them). The first regions run
# serial, which is how a site measures its work before the model sizes it.
function width_under_locks(lock_of, source; n=8, regions=3000)
    width_budget = min(4, Threads.nthreads())
    PP._width_cost_cache[width_budget] = PP.WidthCost(
        [w for w in (2, 4) if w <= width_budget], [10e3, 20e3][1:(width_budget >= 4 ? 2 : 1)],
        [10e3, 20e3][1:(width_budget >= 4 ? 2 : 1)], 200_000)
    site = PP.RegionSite()
    for r in 1:regions
        decision = (modeled=PP.item_work_ready(site.work), use_threads=false, allotment=1, budget=width_budget)
        CB._run_region!(nothing, source, site, decision, n) do i
            hold(lock_of(i), 300_000)
        end
        trial = get(site.trials, n, nothing)
        if trial !== nothing && trial.decision !== nothing
            return trial.decision, Dict(w => PP.median_of(trial, w) for w in trial.options)
        end
    end
    error("the trial did not decide in $regions regions")
end

@testset "a site whose items queue on one lock does not pick a width that loses to serial" begin
    if Threads.nthreads() < 4
        @test_skip "needs julia --threads>=4"
    else
        # Threads waiting on the one lock gain nothing: the width the trial keeps
        # costs no more than serial within the margin a near tie keeps the model's
        # choice for (an exact tie is not a loss).
        shared = ReentrantLock()
        width, seconds = width_under_locks(_ -> shared, :region_shared_lock_test)
        @test seconds[width] <= (1 + PP.TRIAL_MARGIN) * seconds[1]
        # A lock each does not queue: threading is chosen, and it is faster.
        separate = [ReentrantLock() for _ in 1:8]
        width, seconds = width_under_locks(i -> separate[i], :region_separate_lock_test)
        @test width > 1
        @test seconds[width] < seconds[1]
    end
end

@testset "each callback keeps its own site" begin
    p = (; shared_buffers=(; thermal_region_site=Ref{Any}(nothing), density_region_site=Ref{Any}(nothing)))
    thermal, density = CB._region_site(p, :thermal_callback), CB._region_site(p, :density_callback)
    @test thermal !== density
    @test CB._region_site(p, :thermal_callback) === thermal
end

@testset "the thermal and density decisions size from the site's measured work" begin
    if Threads.nthreads() >= 2
        thermal = Ref{Any}(nothing)
        p = (; shared_buffers=(; thermal_region_site=thermal, density_region_site=Ref{Any}(nothing),
                                 policy_env_config=Ref{Any}(ENV7)))
        withenv_plan("SPACEAGORA_THERMAL_CALLBACK_PARALLEL" => "auto", "SPACEAGORA_DENSITY_CALLBACK_PARALLEL" => "auto") do
            # Three single-link spacecraft: the classification keeps them serial, the
            # item threshold too, until the callback has measured them.
            before = CB._thermal_callback_thread_decision(p, 3; heavy_work=false)
            @test !before.use_threads && !before.modeled
            thermal[] = PP.RegionSite(measured_work(1e6), Dict{Int, PP.TimedChoice{Int}}())
            after = CB._thermal_callback_thread_decision(p, 3; heavy_work=false)
            @test after.use_threads && after.modeled && after.allotment >= 2
        end
    end
end

end # module
