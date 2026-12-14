module TimedChoiceTests

# The trial primitive is driven with supplied seconds, never a clock, so the
# verdicts are exact.

using Test
using SpaceAGORA

const POL = SpaceAGORA.SimulationModel.ParallelPolicy

# Plays the whole trial: returns the options handed out in order, the first
# `3 * length(options)` of which are the trial, then `extra` decided uses.
function play!(tc, seconds; extra=2)
    order = Symbol[]
    for _ in 1:(POL.TRIAL_SAMPLES * length(tc.options) + extra)
        opt = POL.next_option(tc)
        push!(order, opt)
        POL.record!(tc, opt, seconds[opt])
    end
    return order
end

@testset "TimedChoice hands out the default, then each alternative, three times" begin
    tc = POL.TimedChoice([:serial, :pool])
    order = play!(tc, Dict(:serial => 1.0, :pool => 1.0))
    @test order[1:6] == [:serial, :serial, :serial, :pool, :pool, :pool]
    @test all(==(:serial), order[7:end])
end

@testset "an alternative must beat the default by the margin" begin
    slight = play!(POL.TimedChoice([:serial, :pool]), Dict(:serial => 1.0, :pool => 0.95))
    @test all(==(:serial), slight[7:end])
    clear = play!(POL.TimedChoice([:serial, :pool]), Dict(:serial => 1.0, :pool => 0.8))
    @test all(==(:pool), clear[7:end])
end

@testset "the median, not one outlier, decides" begin
    tc = POL.TimedChoice([:serial, :pool])
    for s in (1.0, 1.0, 1.0)
        @test POL.next_option(tc) === :serial
        POL.record!(tc, :serial, s)
    end
    # One slow warm-up sample among fast ones does not hide a real win.
    for s in (5.0, 0.5, 0.5)
        @test POL.next_option(tc) === :pool
        POL.record!(tc, :pool, s)
    end
    @test POL.next_option(tc) === :pool
end

@testset "samples past the quota are ignored" begin
    tc = POL.TimedChoice([:serial, :pool])
    play!(tc, Dict(:serial => 1.0, :pool => 0.5))
    POL.record!(tc, :serial, 1000.0)
    POL.record!(tc, :pool, 1000.0)
    @test POL.next_option(tc) === :pool
end

@testset "the first samples after a switch are discarded and the quota is configurable" begin
    tc = POL.TimedChoice([:serial, :pool]; samples=2, warmup=2)
    # Warm-up reports (slow) never reach the medians.
    for s in (9.0, 9.0, 1.0, 1.0)
        @test POL.next_option(tc) === :serial
        POL.record!(tc, :serial, s)
    end
    @test tc.samples[1] == [1.0, 1.0]
    for s in (9.0, 9.0, 0.5, 0.5)
        @test POL.next_option(tc) === :pool
        POL.record!(tc, :pool, s)
    end
    @test tc.samples[2] == [0.5, 0.5]
    @test POL.next_option(tc) === :pool
    # Returning to an option is a switch: its first reports are discarded again.
    POL.restart!(tc, [:pool, :process])
    POL.record!(tc, :pool, 9.0); POL.record!(tc, :pool, 9.0); POL.record!(tc, :pool, 0.5)
    @test tc.samples[1] == [0.5]
end

@testset "the one-time cost must be repaid by the remaining uses" begin
    function verdict(remaining)
        tc = POL.TimedChoice([:serial, :pool])
        tc.hurdle[2] = 3.0          # 3 x a 1 s build
        tc.remaining = remaining
        play!(tc, Dict(:serial => 1.0, :pool => 0.5))
        return tc.decision
    end
    @test verdict(6.0) === :pool    # saves 0.5 s x 6 = 3 s, exactly the hurdle
    @test verdict(5.0) === :serial  # a clear win per use, but never repaid
    @test verdict(Inf) === :pool    # unknown remaining does not block
end

@testset "decide! ends the trial and record! ignores options that left it" begin
    tc = POL.TimedChoice([:serial, :pool])
    POL.decide!(tc, :serial)
    @test POL.next_option(tc) === :serial
    POL.record!(tc, :process, 1.0)  # not an option: no error
    @test isnan(POL.median_of(tc, :pool))
end

end
