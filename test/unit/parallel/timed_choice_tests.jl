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

@testset "TimedChoice alternates the options until each has three samples" begin
    tc = POL.TimedChoice([:serial, :pool])
    order = play!(tc, Dict(:serial => 1.0, :pool => 1.0))
    @test order[1:6] == [:serial, :pool, :serial, :pool, :serial, :pool]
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
    # One slow sample among fast ones does not hide a real win.
    for (route, s) in zip((:serial, :pool, :serial, :pool, :serial, :pool),
                          (1.0, 5.0, 1.0, 0.5, 1.0, 0.5))
        @test POL.next_option(tc) === route
        POL.record!(tc, route, s)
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

@testset "blocks are warmup + 1 uses and only the last of each is recorded" begin
    tc = POL.TimedChoice([:serial, :pool]; samples=2, warmup=2)
    order = Symbol[]
    for k in 1:12
        opt = POL.next_option(tc)
        push!(order, opt)
        POL.record!(tc, opt, k)   # the use number tells which reports were kept
    end
    @test order[1:12] == [fill(:serial, 3); fill(:pool, 3); fill(:serial, 3); fill(:pool, 3)]
    @test tc.samples[1] == [3.0, 9.0]
    @test tc.samples[2] == [6.0, 12.0]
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

# Runs `uses` calls of the solve loop; `cost(option, k)` is the injected time of
# use `k`. Returns the options handed out.
function drive!(tc, cost, uses)
    handed = Symbol[]
    for k in 1:uses
        opt = POL.next_option(tc)
        push!(handed, opt)
        POL.record!(tc, opt, cost(opt, k))
    end
    return handed
end

const REALISTIC = () -> POL.TimedChoice([:serial, :pool]; samples=5, warmup=2)

@testset "slow first ticks do not decide the trial" begin
    tc = REALISTIC()
    drive!(tc, (o, k) -> k <= 10 ? 100.0 : (o === :serial ? 2.0 : 1.0), 40)
    @test tc.decision === :pool
end

@testset "one stall on a window of uses does not decide the trial" begin
    for start in 1:30
        tc = REALISTIC()
        drive!(tc, (o, k) -> start <= k < start + 3 ? 50.0 : (o === :serial ? 2.0 : 1.0), 40)
        @test tc.decision === :pool
    end
end

@testset "a near tie keeps the default" begin
    tc = REALISTIC()
    drive!(tc, (o, k) -> o === :serial ? 1.0 : 0.97, 40)
    @test tc.decision === :serial
end

@testset "a re-check follows a change in the best route, at bounded cost" begin
    tc = REALISTIC()
    switched = 100
    cost(o, k) = k <= switched ? (o === :serial ? 1.0 : 2.0) : (o === :serial ? 3.0 : 1.0)
    drive!(tc, cost, 2000)
    @test tc.decision === :pool
    # Uses on the route that lost the last trial stay within the documented
    # fraction q * (warmup + 1) / RECHECK_FIRST_USES of the decided uses, plus
    # the first trial's 5 * 3.
    stable = drive!(REALISTIC(), (o, k) -> o === :serial ? 1.0 : 2.0, 2000)
    losing = count(==(:pool), stable)
    first_trial = 5 * 3
    rechecks = 5   # 64 + 128 + 256 + 512 + 1024 uses fit in 2000
    @test losing <= first_trial + rechecks * 3 * 3
    @test count(==(:serial), stable[1:30]) == 15
end

@testset "a changed verdict restarts the wait, so a later phase is caught soon" begin
    # The pool wins on heavy uses; a long phase of cheap uses (serial wins, and is
    # confirmed several times, doubling the wait) is followed by heavy uses again.
    heavy(k) = k <= 100 || k > 1100
    cost(o, k) = heavy(k) ? (o === :serial ? 2.0 : 1.0) : (o === :serial ? 0.015 : 0.025)
    handed = drive!(REALISTIC(), cost, 2000)
    @test count(==(:pool), handed[150:1100]) < 100       # the cheap phase runs serial
    # ponytail: the wait after a confirmed cheap phase can reach its doubled length;
    # here at most 512 uses plus one re-trial before the pool is back.
    @test count(==(:serial), handed[1101:2000]) <= 512 + 9
    @test all(==(:pool), handed[1700:2000])
end

@testset "a route far slower than the incumbent is dropped from a re-check" begin
    tc = REALISTIC()
    handed = drive!(tc, (o, k) -> o === :serial ? 1.0 : 10.0, 64 + 30)
    @test tc.decision === :serial
    @test count(==(:pool), handed[65:end]) <= 3   # one block, then dropped
end

@testset "a decision set by decide! is never re-checked" begin
    tc = REALISTIC()
    POL.decide!(tc, :serial)
    handed = drive!(tc, (o, k) -> 1.0, 1000)
    @test all(==(:serial), handed)
end

@testset "a route recorded as Inf loses, in the trial and in a re-check" begin
    tc = REALISTIC()
    drive!(tc, (o, k) -> o === :serial ? 1.0 : Inf, 300)
    @test tc.decision === :serial
end

@testset "a decision with a hurdle is not re-checked" begin
    tc = REALISTIC()
    tc.hurdle[2] = 1.0
    handed = drive!(tc, (o, k) -> o === :serial ? 2.0 : 1.0, 1000)
    @test tc.decision === :pool
    @test all(==(:pool), handed[40:end])
end

@testset "restart! resets the re-check schedule" begin
    tc = REALISTIC()
    drive!(tc, (o, k) -> 1.0, 200)
    POL.restart!(tc, [:serial, :process])
    @test tc.decision === nothing
    @test tc.interval == POL.RECHECK_FIRST_USES
    drive!(tc, (o, k) -> 1.0, 40)
    @test tc.decision === :serial
end

@testset "decide! ends the trial and record! ignores options that left it" begin
    tc = POL.TimedChoice([:serial, :pool])
    POL.decide!(tc, :serial)
    @test POL.next_option(tc) === :serial
    POL.record!(tc, :process, 1.0)  # not an option: no error
    @test isnan(POL.median_of(tc, :pool))
end

# ---- cyclic step costs: random blocks and a trimmed mean ----

# A heavy step (a guidance tick) on every `period`-th use, light otherwise; the
# pool is 20% cheaper on every use.
cyclic(period) = (o, k) -> (k % period == 0 ? 0.026 : 0.007) * (o === :pool ? 0.8 : 1.0)

const RANDOM_BLOCKS = seed -> POL.TimedChoice([:serial, :pool]; samples=32, warmup=1,
                                              block_lengths=8:24, trim=0.03, seed)

@testset "random blocks pick the faster route under a cyclic cost" begin
    for period in (2, 3, 4, 7), seed in 1:5
        tc = RANDOM_BLOCKS(seed)
        drive!(tc, cyclic(period), 2000)
        @test tc.decision === :pool
    end
end

@testset "fixed blocks lock onto a cycle that divides them" begin
    # Blocks of 3 alternate, so with a period of 2 the serial samples fall on
    # odd uses (light) and the pool's on even uses (heavy): the slower route
    # wins. This is what the random blocks above prevent.
    tc = REALISTIC()
    drive!(tc, cyclic(2), 200)
    @test tc.decision === :serial
end

@testset "the trimmed mean drops a lone spike but keeps a regular heavy step" begin
    spike = POL.TimedChoice([:serial]; samples=32, trim=0.03)
    for k in 1:32
        POL.record!(spike, :serial, k == 7 ? 20.0 : 1.0)
    end
    @test POL.median_of(spike, :serial) ≈ 1.0

    regular = POL.TimedChoice([:serial]; samples=35, trim=0.03)
    for k in 1:35
        POL.record!(regular, :serial, k % 7 == 0 ? 26.0 : 7.0)
    end
    true_mean = (26 + 6 * 7) / 7
    @test abs(POL.median_of(regular, :serial) - true_mean) / true_mean < 0.06
    # The median would report the light step.
    plain = POL.TimedChoice([:serial]; samples=35)
    for k in 1:35
        POL.record!(plain, :serial, k % 7 == 0 ? 26.0 : 7.0)
    end
    @test POL.median_of(plain, :serial) == 7.0
end

@testset "a trial given only samples and warmup behaves as before" begin
    tc = POL.TimedChoice([:serial, :pool]; samples=2, warmup=2)
    @test tc.block_lengths == 3:3
    @test tc.trim == 0
    for s in (1.0, 5.0, 2.0, 9.0)
        POL.record!(tc, :serial, s)   # the first two are warm-up
    end
    @test POL.median_of(tc, :serial) == 2.0
end

@testset "a trial continued from another goes on where that one is" begin
    use!(tc, seconds) = (o = POL.next_option(tc); POL.record!(tc, o, seconds[o]); o)
    faster, slower = (serial=1.0, pool=0.1), (serial=1.0, pool=5.0)
    donor = POL.TimedChoice([:serial, :pool]; samples=2)
    while donor.decision === nothing
        use!(donor, faster)
    end
    @test donor.decision === :pool

    # The pool now loses. The verdict holds until the re-check, which finds that.
    tc = POL.continued(donor)
    @test all(use!(tc, slower) === :pool for _ in 1:(POL.RECHECK_FIRST_USES - 1))
    for _ in 1:8
        use!(tc, slower)
    end
    @test tc.decision === :serial
    @test donor.decision === :pool                  # the donor is untouched

    # The wait for the re-check carries over instead of starting again.
    for _ in 1:(POL.RECHECK_FIRST_USES - 3)
        use!(donor, faster)
    end
    late = POL.continued(donor)
    @test [use!(late, slower) for _ in 1:3][1:2] == [:pool, :pool]
    @test late.decision === nothing                 # the third use began the re-check

    # A re-check ends although the trial is continued on every use.
    uses = 0
    while late.decision === nothing && uses < 20
        late = POL.continued(late)
        use!(late, slower)
        uses += 1
    end
    @test late.decision === :serial

    # A verdict that is never re-checked stays so.
    fixed = POL.decide!(POL.TimedChoice([:serial, :pool]), :serial)
    @test POL.continued(fixed).recheck_at == typemax(Int)
end

@testset "a new thread budget goes on from the route trial of the nearest one" begin
    nearest = SpaceAGORA.SimulationModel.SimulationCallbacks._nearest_route_trial
    verdict(o) = POL.decide!(POL.TimedChoice([:serial, :pool]), o)
    bucket = 4
    trials = Dict{Int, Any}(bucket + 64 * 64 => verdict(:pool), bucket + 64 * 12 => verdict(:serial),
                            bucket + 1 + 64 * 6 => verdict(:pool))                  # another batch size
    @test nearest(trials, bucket, 6).decision === :serial
    @test nearest(trials, bucket, 48).decision === :pool
    @test nearest(Dict{Int, Any}(), bucket, 8) === nothing
end

@testset "seeded starts on a verdict and re-checks it after RECHECK_FIRST_USES" begin
    tc = POL.seeded([:serial, :pool], :pool)
    @test tc.decision === :pool
    for _ in 1:(POL.RECHECK_FIRST_USES - 1)
        @test POL.next_option(tc) === :pool
    end
    @test tc.decision === :pool
    POL.next_option(tc)            # the re-check begins: the options are timed again
    @test tc.decision === nothing
end

@testset "end_trial! decides on the samples the trial has" begin
    tc = POL.TimedChoice([:serial, :pool]; samples=5)
    for opt in (:serial, :pool), _ in 1:2
        POL.record!(tc, opt, opt === :pool ? 0.5 : 1.0)
    end
    POL.end_trial!(tc)
    @test POL.next_option(tc) === :pool     # 2 samples each, the pool wins by the margin
    @test tc.decision === :pool
end

end
