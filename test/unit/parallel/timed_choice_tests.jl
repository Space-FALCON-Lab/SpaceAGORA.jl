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

end
