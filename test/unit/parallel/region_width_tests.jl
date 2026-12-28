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

@testset "a site keeps its trials apart for each budget and takes them up again" begin
    PP._width_cost_cache[4] = PP.WidthCost([2, 4], [10e3, 20e3], [10e3, 20e3], 200_000)
    site = PP.RegionSite(measured_work(100e3), Dict{Int, PP.TimedChoice{Int}}())
    wide = PP.width_trial!(site, 32, BUDGET)
    narrow = PP.width_trial!(site, 32, 4)
    @test narrow !== wide
    @test maximum(narrow.options) <= 4
    @test PP.width_trial!(site, 32, 4) === narrow
    @test PP.width_trial!(site, 32, BUDGET) === wide

end

@testset "a new budget starts from what a wider one has timed" begin
    site = PP.RegionSite(measured_work(100e3), Dict{Int, PP.TimedChoice{Int}}())
    wide = PP.width_trial!(site, 32, BUDGET)
    while wide.decision === nothing
        width = PP.next_option(wide)
        PP.record!(wide, width, 1e-3 / width)
    end
    narrow = PP.width_trial!(site, 32, 3)
    # Widths 1 and 2 are known, 3 is not.
    @test sort(narrow.options) == [1, 2, 3]
    tried = Set{Int}()
    while narrow.decision === nothing
        width = PP.next_option(narrow)
        narrow.decision === nothing && push!(tried, width)
        PP.record!(narrow, width, 1e-3 / width)
    end
    @test tried == Set(3)
    @test narrow.decision == 3
    # Two items run at 1 or 2 threads whichever budget: one trial serves both.
    @test PP.width_trial!(site, 2, BUDGET) === PP.width_trial!(site, 2, 3)
end

@testset "a narrower budget takes the wider one's start-up costs" begin
    lock(PP._width_cost_lock) do
        saved = copy(PP._width_cost_cache)
        empty!(PP._width_cost_cache)
        table = PP._width_cost_cache[8] = PP.WidthCost([2, 4, 8], [1e3, 2e3, 3e3], [1e3, 2e3, 3e3], 200_000)
        @test PP.width_costs(6) === table
        @test PP.start_join_cost_ns(PP.width_costs(6), 6) == 3e3
        empty!(PP._width_cost_cache); merge!(PP._width_cost_cache, saved)
    end
end

# Runs a site's trial on injected region times, as `_run_region!` does: takes
# the width it hands out and reports that width's time. Returns the uses until
# the trial decided, or `nothing`.
function drive!(trial, seconds; limit=3000)
    for use in 1:limit
        width = PP.next_option(trial)
        trial.decision === nothing || return use
        PP.record!(trial, width, seconds(width))
    end
    return nothing
end
fresh_trial(items=32) = PP.width_trial!(PP.RegionSite(measured_work(100e3), Dict{Int, PP.TimedChoice{Int}}()), items, BUDGET)

@testset "the trial finds a width the model did not propose, and serial when it wins" begin
    model_pick = first(PP.predicted_widths(measured_work(100e3), 32, BUDGET))
    @test model_pick == 7
    # Contention makes width 2 the fastest; the model offered 7 first.
    trial = fresh_trial()
    @test drive!(trial, w -> Dict(1 => 1.0e-2, 2 => 3.0e-3, 4 => 5.0e-3, 7 => 6.0e-3)[w]) !== nothing
    @test trial.decision == 2
    # Threading loses everywhere: serial.
    trial = fresh_trial()
    @test drive!(trial, w -> Dict(1 => 1.0e-3, 2 => 2.0e-3, 4 => 3.0e-3, 7 => 4.0e-3)[w]) !== nothing
    @test trial.decision == 1
    # The model's pick stays when nothing beats it by the margin.
    trial = fresh_trial()
    drive!(trial, w -> Dict(1 => 1.0e-2, 2 => 5.0e-3, 4 => 5.0e-3, 7 => 4.8e-3)[w])
    @test trial.decision == 7
end

@testset "one outlier sample 50 times the rest does not flip the pick" begin
    seconds = Dict(1 => 1.0e-2, 2 => 3.0e-3, 4 => 5.0e-3, 7 => 6.0e-3)
    for stalled in (2, 4, 7, 1), at in (3, 9, 15)       # a stall on any width, early or late in the trial
        trial = fresh_trial()
        uses = 0
        drive!(trial, function (w)
            uses += 1
            return w == stalled && uses == at ? 50 * seconds[w] : seconds[w]
        end)
        @test trial.decision == 2
    end
end

@testset "the trial is short: eight samples a width" begin
    trial = fresh_trial()
    used = drive!(trial, w -> Dict(1 => 1.0e-2, 2 => 3.0e-3, 4 => 5.0e-3, 7 => 6.0e-3)[w])
    @test used < 4 * 8 * 7                                  # four widths, eight samples, blocks of up to six
end

@testset "a re-check drops its highest and lowest sample, so one stall cannot switch the width" begin
    seconds = Dict(1 => 1.0e-2, 2 => 3.0e-3, 4 => 5.0e-3, 7 => 6.0e-3)
    trial = fresh_trial()
    drive!(trial, w -> seconds[w])
    @test trial.decision == 2
    for _ in 1:200                                  # decided uses, up to the first re-check
        trial.decision === nothing && break
        PP.next_option(trial)
    end
    @test trial.decision === nothing
    at_two, planted = findfirst(==(2), trial.options), false
    for _ in 1:1000
        width = PP.next_option(trial)
        trial.decision === nothing || break
        PP.record!(trial, width, seconds[width])
        if !planted && length(trial.samples[at_two]) >= 2     # one stall among width 2's re-check samples
            trial.samples[at_two][2] *= 50
            planted = true
        end
    end
    @test planted
    @test trial.decision == 2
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
