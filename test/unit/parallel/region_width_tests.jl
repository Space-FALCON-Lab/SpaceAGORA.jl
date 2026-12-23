module RegionWidthTests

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

@testset "the first regions are warm-up and the model needs a full set of samples" begin
    work = PP.ItemWork()
    for region in 1:(PP.ITEM_WORK_WARMUP + PP.ITEM_WORK_SAMPLES)
        @test !PP.item_work_ready(work)
        fill!(PP.item_ns_scratch!(work, 4), region <= PP.ITEM_WORK_WARMUP ? 1e9 : 100.0)   # compiling, then steady
        PP.record_item_work!(work, 4)
    end
    @test PP.item_work_ready(work)
    @test work.mean_ns == fill(100.0, PP.ITEM_WORK_SAMPLES)
    PP.record_item_work!(work, 4)
    @test length(work.mean_ns) == PP.ITEM_WORK_SAMPLES   # ready: nothing more is recorded
end

@testset "predicted widths: serial for tiny work, threaded for large, bounded by the heaviest item" begin
    # 64 items of 50 ns are 3.2 us of work, less than the cheapest region start.
    @test first(PP.predicted_widths(measured_work(50.0), 64, BUDGET)) == 1
    # 64 items of 100 us: the widest width first. The model only orders: serial is
    # last, not left out, since contention it cannot see could make it the best.
    large = PP.predicted_widths(measured_work(100e3), 64, BUDGET)
    @test first(large) == 7
    @test last(large) == 1
    @test sort(large) == [1, 2, 4, 7]
    # Two items of 1 ms split in two; a third width has no item to take.
    @test first(PP.predicted_widths(measured_work(1e6), 2, BUDGET)) == 2
    # One item of 6 ms among 63 of 10 us: past width 2 the heaviest item bounds the region.
    @test first(PP.predicted_widths(measured_work(10e3; items=64, heaviest_ns=6e6), 64, BUDGET)) == 2
    # The model's choice is options[1] of the trial.
    @test PP.predicted_widths(measured_work(50.0), 64, BUDGET)[1] == 1
    # Asking again for the same region allocates nothing.
    work = measured_work(100e3)
    PP.predicted_widths(work, 64, BUDGET)
    @test PP.predicted_widths(work, 64, BUDGET) === work.widths
    @test @allocated(PP.predicted_widths(work, 64, BUDGET)) == 0
end

@testset "a site with measured work threads without the item threshold, minimum budget or nested gate" begin
    if Threads.nthreads() < 2
        @test_skip "needs julia --threads>=2"
    else
        heavy, tiny = measured_work(1e6), measured_work(50.0)
        # Before it measures anything: the fixed rules, as before.
        unmeasured = PP.ItemWork()
        @test !decide(2, unmeasured).use_threads                      # 2 < threshold 8
        @test !decide(2, unmeasured).modeled
        @test decide(64, unmeasured).budget == BUDGET
        @test !decide(64, unmeasured; env=SpaceAGORA.SimulationModel.PolicyDecisionEnvConfig(
            BUDGET, false, 4, 16, 4, 16, true, true)).use_threads     # budget 7 < thermal minimum 16
        # Measured: the item threshold (2 items, below 8) and the minimum budget (7, below
        # 16) no longer keep 1 ms items serial ...
        d = decide(2, heavy)
        @test d.modeled && d.use_threads && d.allotment == 2
        # ... and many cheap items no longer thread because there are many.
        d = decide(64, tiny)
        @test d.modeled && !d.use_threads && d.allotment == 1
        # The nested gate declined 16 items on a budget of 7 (more than 2 per thread).
        @test !decide(16, unmeasured; outer_active=true, allow_with_outer=true, threshold=1).use_threads
        d = decide(16, heavy; outer_active=true, allow_with_outer=true)
        @test d.use_threads && d.allotment == 7
    end
end

@testset "the gates the model does not replace still apply" begin
    if Threads.nthreads() >= 2
        heavy = measured_work(1e6)
        @test !decide(16, heavy; outer_active=true, allow_with_outer=false).use_threads
        @test !decide(16, heavy; outer_active=true, allow_with_outer=false).modeled
        @test !PP.thread_policy_decision(16, ENV7; mode=:off, threshold=1, work=heavy).use_threads
        forced = PP.thread_policy_decision(16, ENV7; mode=:on, threshold=64, work=heavy)
        @test forced.use_threads && !forced.modeled
        # Light work by classification keeps a callback serial until it has measured
        # otherwise; measured, the work decides.
        @test !decide(16, PP.ItemWork(); heavy_only=true, heavy_work=false).use_threads
        d = decide(16, heavy; heavy_only=true, heavy_work=false)
        @test d.modeled && d.use_threads
        # Not under the policy that sizes by model.
        legacy = SpaceAGORA.SimulationModel.PolicyDecisionEnvConfig(BUDGET, false, 4, 16, 4, 16, true, false)
        @test !decide(2, heavy; env=legacy).modeled
    end
end

@testset "a site has one trial per item count, led by the model's choice" begin
    site = PP.RegionSite(measured_work(100e3), Dict{Int, PP.TimedChoice{Int}}())
    @test PP.width_trial!(site, 32, BUDGET) === PP.width_trial!(site, 32, BUDGET)
    @test PP.width_trial!(site, 32, BUDGET).options[1] == 7
    @test PP.width_trial!(site, 16, BUDGET) !== PP.width_trial!(site, 32, BUDGET)
    @test sort(PP.width_trial!(site, 32, BUDGET).options) == [1, 2, 4, 7]
    # One item has one width: decided without a trial.
    one = PP.RegionSite(measured_work(1.0), Dict{Int, PP.TimedChoice{Int}}())
    @test PP.width_trial!(one, 1, BUDGET).decision == 1

end

# Runs a site's trial on injected region times, as `_run_region!` does: the
# runner keeps `remaining` up to date and reports the time of the width it was
# handed. Returns the uses until the trial decided, or `nothing`.
function drive!(trial, seconds; remaining=1e6, limit=3000)
    for use in 1:limit
        trial.remaining = remaining
        width = PP.next_option(trial)
        trial.decision === nothing || return use
        PP.record!(trial, width, seconds[width])
    end
    return nothing
end
fresh_trial(items=32) = PP.width_trial!(PP.RegionSite(measured_work(100e3), Dict{Int, PP.TimedChoice{Int}}()), items, BUDGET)

@testset "the trial finds a width the model did not propose, and serial when it wins" begin
    model_pick = first(PP.predicted_widths(measured_work(100e3), 32, BUDGET))
    @test model_pick == 7
    # Contention makes width 2 the fastest; the model offered 7 first.
    trial = fresh_trial()
    @test drive!(trial, Dict(1 => 1.0e-2, 2 => 3.0e-3, 4 => 5.0e-3, 7 => 6.0e-3)) !== nothing
    @test trial.decision == 2
    # Threading loses everywhere: serial.
    trial = fresh_trial()
    @test drive!(trial, Dict(1 => 1.0e-3, 2 => 2.0e-3, 4 => 3.0e-3, 7 => 4.0e-3)) !== nothing
    @test trial.decision == 1
    # The model's pick stays when nothing beats it by the margin.
    trial = fresh_trial()
    drive!(trial, Dict(1 => 1.0e-2, 2 => 5.0e-3, 4 => 5.0e-3, 7 => 4.8e-3))
    @test trial.decision == 7
end

@testset "a clear loser is dropped once every width has had 4 blocks, not before" begin
    trial = fresh_trial()
    seconds = Dict(1 => 1.0e-2, 2 => 3.0e-3, 4 => 3.1e-3, 7 => 3.2e-3)   # serial is 3x the leader
    first_drop = nothing
    for use in 1:2000
        trial.remaining = 1e6
        width = PP.next_option(trial)
        trial.decision === nothing || break
        PP.record!(trial, width, seconds[width])
        if first_drop === nothing && any(trial.dropped)
            first_drop = use
            @test all(>=(PP.DROP_BLOCKS), trial.blocks)     # not before every width had 4 blocks
            @test trial.dropped[findfirst(==(1), trial.options)]     # the loser, and only widths 2x worse go
        end
    end
    @test first_drop !== nothing
    @test !trial.dropped[findfirst(==(2), trial.options)]     # the best is never dropped
    # Widths within the margin of the leader stay in.
    close_trial = fresh_trial()
    drive!(close_trial, Dict(1 => 1.2e-2, 2 => 3.0e-3, 4 => 3.3e-3, 7 => 3.6e-3))
    @test !any(close_trial.dropped[findall(w -> w != 1, close_trial.options)])
end

@testset "a site with little work to come does not run the whole ladder" begin
    seconds = Dict(1 => 1.0e-3, 2 => 5.0e-3, 4 => 5.0e-3, 7 => 5.0e-3)
    short = drive!(fresh_trial(), seconds; remaining=20.0)
    long = drive!(fresh_trial(), seconds; remaining=1e6)
    @test short < long
    trial = fresh_trial()
    drive!(trial, seconds; remaining=20.0)
    @test trial.decision == 1
    # Without a count of regions to come the trial is not cut short.
    @test drive!(fresh_trial(), seconds; remaining=Inf) == long
end

@testset "the trace line names the regions run and each item count's width" begin
    site = PP.RegionSite(measured_work(100e3), Dict{Int, PP.TimedChoice{Int}}())
    PP.decide!(PP.width_trial!(site, 32, BUDGET), 4)
    site.regions .= [3, 9]
    line = PP.format_region_site("thermal_callback", site)
    @test occursin("serial 3, threaded 9", line)
    @test occursin("32=4", line)
    @test occursin("work not yet measured", PP.format_region_site("x", PP.RegionSite()))
end

end # module
