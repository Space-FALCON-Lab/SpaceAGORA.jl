using Random
using Test
using SpaceAGORA

const PC = SpaceAGORA.SimulationModel.ParallelCost

# The ratio assertions in this file describe a quiet, dedicated machine. Hosted
# CI runners share cores and clock unpredictably (a 4x workload measured 1.66x
# on one run, and line-coverage instrumentation inflates tight loops about
# twofold), so there the measurements still run, for coverage and for the
# positivity checks, but the ratios are recorded as skipped rather than
# asserted. Set SPACEAGORA_TIMING_ASSERTS=1 to force them on.
const _TIMING_RATIOS = get(ENV, "SPACEAGORA_TIMING_ASSERTS", "") == "1" ||
    (get(ENV, "CI", "") != "true" && Base.JLOptions().code_coverage == 0)
macro timing_test(ex)
    return :( _TIMING_RATIOS ? (@test $(esc(ex))) : (@test_skip $(esc(ex))) )
end

@testset "Sign test matches the binomial tail" begin
    # Hand-checked two-sided Binomial(n, 1/2) tail probabilities.
    @test PC._sign_test_two_sided(5, 5) ≈ 2 * (1 / 32) atol = 1e-12
    @test PC._sign_test_two_sided(4, 5) ≈ 2 * (6 / 32) atol = 1e-12
    @test PC._sign_test_two_sided(3, 5) ≈ 1.0 atol = 1e-12   # clamped
    @test PC._sign_test_two_sided(10, 10) ≈ 2 * (1 / 1024) atol = 1e-12
    # Symmetry: 2-of-5 is as extreme as 3-of-5.
    @test PC._sign_test_two_sided(2, 5) == PC._sign_test_two_sided(3, 5)
    @test PC._sign_test_two_sided(0, 0) == 1.0
    # 12 of 15 clears 0.05; 10 of 15 does not.
    @test PC._sign_test_two_sided(12, 15) <= 0.05
    @test PC._sign_test_two_sided(10, 15) > 0.05
end

# Deterministic work of a controllable size, reading from a runtime-filled
# buffer so the kernel cannot be constant-folded.
#
# This is not incidental. An earlier version of this file spun on a literal
# (`_spin(512)`), which Julia folded to a constant before timing, and the
# measurement came back at a fraction of a nanosecond -- reporting the cost of
# returning a constant rather than of doing the work. A 4x-work comparison then
# read as 137x. The `timed_min` sink defeats dead-code elimination but not
# constant folding, so a pure kernel must be given opaque inputs.
const _SPIN_BUF = [1.0 + i * 1e-9 for i in 1:32768]

function _spin(n::Int)::Float64
    acc = 0.0
    @inbounds @simd for i in 1:n
        acc = muladd(_SPIN_BUF[i], 1.0000001, acc)
    end
    return acc
end

@testset "Noise floor separates cheap from elided" begin
    floor_ns = PC.timing_noise_floor()
    @test floor_ns > 0.0
    # Real work must clear the harness floor by a wide margin, or the
    # measurement is not measuring anything.
    @timing_test PC.timed_min(() -> _spin(4096)) > 10 * floor_ns

    # And the failure mode is detectable: a folded literal kernel sits at the
    # floor. This is the regression guard for the bug described above.
    folded() = 0.0
    @timing_test PC.timed_min(folded) < 5 * floor_ns
end

@testset "timed_min recovers relative cost" begin
    # Sizes large enough that the kernel, not the per-call overhead of the
    # closure and the sink, is what is being timed. At 512 and 2048 elements
    # on a hosted CI runner the fixed cost dominated: 4x the work read as
    # 1.66x, and the per-lane ratio as 0.42.
    t1 = PC.timed_min(() -> _spin(8192))
    t4 = PC.timed_min(() -> _spin(32768))
    @test t1 > 0.0
    @test t4 > 0.0
    # Ratios are far more stable than absolute durations, so the model's
    # consumers use them and so does this test. Wide bounds: the point is that
    # 4x the work reads as several times the cost, not that it reads as exactly
    # 4.00x -- SIMD width and loop overhead make the true factor machine-specific.
    @timing_test 2.0 < t4 / t1 < 8.0
    # Per-lane cost should be near-constant across sizes once the kernel is
    # opaque -- this is what a correctly-scaling estimator looks like.
    @timing_test 0.6 < (t4 / 32768) / (t1 / 8192) < 1.7
end

@testset "timed_min is not fooled by one-sided interference" begin
    # Interference is additive and one-sided: a disturbed sample is longer,
    # never shorter. So the minimum over windows should track the clean cost
    # while the mean is dragged upward. Deterministic, not random: every third
    # call does an order of magnitude more work.
    clean = PC.timed_min(() -> _spin(1024); k = 9)

    counter = Ref(0)
    disturbed = PC.timed_min(k = 9) do
        counter[] += 1
        counter[] % 3 == 0 ? _spin(10_240) : _spin(1024)
    end

    mean_inflation = disturbed / clean
    # The disturbed workload averages ~4x the clean one (1/3 of calls at 10x).
    # The minimum cannot fully escape it here, because interference recurs
    # inside every window -- which is the honest result and the reason the
    # estimator is paired with interleaving rather than relied on alone.
    # What must hold is that it never reads *below* clean, i.e. the estimator
    # is not optimistic.
    @timing_test mean_inflation > 0.9
end

@testset "paired_compare identifies a large true difference" begin
    cmp = PC.paired_compare(() -> _spin(256), () -> _spin(4096); pairs = 15)
    @timing_test cmp.wins_a > cmp.wins_b
    @timing_test cmp.significant
    @timing_test cmp.median_ratio < 1.0          # A is cheaper, so ta/tb < 1
end

@testset "paired_compare does not manufacture a winner from noise" begin
    # Same work on both sides. A clean interleave should split the pairs; a
    # systematic order bias would show as a sweep for whichever side is
    # measured first, which is exactly the failure this check is here to catch.
    cmp = PC.paired_compare(() -> _spin(1024), () -> _spin(1024); pairs = 15)
    @timing_test cmp.wins_a > 0
    @timing_test cmp.wins_b > 0
    @timing_test 0.5 < cmp.median_ratio < 2.0
end

# ── Confidence-interval decisions ────────────────────────────────────────────
#
# Fabricated block times throughout: the rule's guarantees are about the noise
# distribution, so they are checked against known noise, not against the clock.

# Student t with 2 degrees of freedom: the heavy tail the sweep's timings have.
student_t2(rng) = randn(rng) / sqrt(-log(rand(rng)))

# One comparison through the production path. `pair_noise(rng)` is the
# challenger-over-incumbent log ratio's noise for one pair; `theta` is the
# true log ratio. The noise is drawn when a pair starts, so both blocks of the
# pair see it. Returns the verdict.
function ci_compare_fabricated(rng, theta, pair_noise; max_cost_ns = Inf)
    calls = 0
    e = 0.0
    measure(arm) = begin
        calls += 1
        isodd(calls) && (e = pair_noise(rng))
        return exp(arm == 2 ? theta + e : 0.0)
    end
    return PC.paired_ci_compare(measure, 10, max_cost_ns)[1]
end

const _CI_COMPARISONS = 2000

function challenger_rate(theta, pair_noise)
    rng = Random.Xoshiro(1)
    picks = count(_ -> ci_compare_fabricated(rng, theta, pair_noise) === :challenger, 1:_CI_COMPARISONS)
    return picks / _CI_COMPARISONS
end

# delta, plus three standard deviations of the observed rate.
const _CI_SLACK = 3 * sqrt(PC.CALIBRATION_DELTA * (1 - PC.CALIBRATION_DELTA) / _CI_COMPARISONS)

@testset "median_interval is the exact sign-test interval" begin
    # P(Bin(8, 1/2) <= 0) * 2 = 2/256 <= 0.01 < 2 * 9/256: one rank off each end.
    @test PC.median_interval(collect(1.0:8.0), 0.01) == (1.0, 8.0)
    # 2 * 1/128 > 0.01: seven values exclude nothing at this level.
    @test PC.median_interval(collect(1.0:7.0), 0.01) == (-Inf, Inf)
    @test PC.median_interval(Float64[], 0.01) == (-Inf, Inf)
    # The input order does not matter.
    @test PC.median_interval([3.0, 1.0, 2.0, 8.0, 7.0, 5.0, 6.0, 4.0], 0.01) == (1.0, 8.0)
end

@testset "ci_verdict decides on the interval against zero and log(1 - epsilon)" begin
    @test PC.ci_verdict(collect(range(-0.3, -0.01; length = 8))) === :challenger
    # log(0.95) = -0.0513 is below every value: the challenger is not worse by
    # more than epsilon, and not shown to be better.
    @test PC.ci_verdict(collect(range(-0.04, 0.2; length = 8))) === :incumbent
    @test PC.ci_verdict([-0.1, -0.1, -0.1, -0.1, 0.1, 0.1, 0.1, 0.1]) === :undecided
end

@testset "paired_ci_compare alternates ABBA" begin
    arms = Int[]
    measure(arm) = (push!(arms, arm); 1.0)
    verdict, pairs = PC.paired_ci_compare(measure, 10, Inf)
    @test arms[1:8] == [1, 2, 2, 1, 1, 2, 2, 1]
    # Identical arms: certified at the first look, 8 pairs.
    @test verdict === :incumbent
    @test pairs == 8 && length(arms) == 16
end

@testset "a heavy-tailed A/A comparison picks the challenger at most delta of the time" begin
    # Fails under a fixed 10% margin on one pair: P(0.1 * t2 < log(0.9)) ~ 0.2.
    @test challenger_rate(0.0, rng -> 0.1 * student_t2(rng)) <= PC.CALIBRATION_DELTA + _CI_SLACK
end

@testset "a slower challenger is never picked" begin
    @test challenger_rate(log(1.2), rng -> 0.1 * student_t2(rng)) == 0.0
end

@testset "a 7% gain the 10% margin rejected is captured" begin
    # A margin rule pins this with probability ~ Phi((log 0.9 - log 0.93) / 0.02) = 0.05.
    rate = challenger_rate(log(0.93), rng -> 0.02 * randn(rng))
    @test rate >= 1 - PC.CALIBRATION_DELTA - _CI_SLACK
end

@testset "a regime shared by both blocks of a pair cancels" begin
    # Each block carries its own small noise; the 1.0 / 1.3 regime multiplies
    # both blocks of the pair and so drops out of their ratio.
    rng = Random.Xoshiro(1)
    picked = 0
    for _ in 1:_CI_COMPARISONS
        regime = 0.0
        calls = 0
        measure(arm) = begin
            calls += 1
            isodd(calls) && (regime = rand(rng) < 0.25 ? log(1.3) : 0.0)
            return exp(regime + 0.02 * randn(rng))
        end
        picked += PC.paired_ci_compare(measure, 10, Inf)[1] === :challenger
    end
    @test picked / _CI_COMPARISONS <= PC.CALIBRATION_DELTA + _CI_SLACK
end

@testset "the cost budget ends a comparison undecided" begin
    pair_cost_ns = 10 * (100.0 + 100.0)
    verdict, pairs = PC.paired_ci_compare(_ -> 100.0, 10, pair_cost_ns / 2)
    @test verdict === :undecided && pairs == 1
    # Enough budget for the first look: identical arms are certified there.
    verdict, pairs = PC.paired_ci_compare(_ -> 100.0, 10, 8 * pair_cost_ns)
    @test verdict === :incumbent && pairs == 8
end

@testset "an arm that cannot be measured loses at once" begin
    @test PC.paired_ci_compare(arm -> arm == 2 ? Inf : 100.0, 10, Inf)[1] === :incumbent
    @test PC.paired_ci_compare(arm -> arm == 1 ? Inf : 100.0, 10, Inf)[1] === :challenger
    # Both unmeasurable: nothing to prefer, keep the incumbent.
    @test PC.paired_ci_compare(_ -> Inf, 10, Inf)[1] === :incumbent
end
