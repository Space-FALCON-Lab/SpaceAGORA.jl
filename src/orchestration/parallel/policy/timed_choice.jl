# ponytail: the re-check samples only the options of the last trial, on a
# geometric schedule that restarts when the verdict changes; a smarter
# scheduler (drift detection) is the upgrade if the schedule's bounded overhead
# ever shows up in a profile. A trial runs real
# work whose result is bit-identical on every option, so a slow option only
# costs time, never correctness.
"""
    TimedChoice(options; samples=TRIAL_SAMPLES, warmup=0, block_lengths=(warmup+1):(warmup+1),
                trim=0.0, seed=0)

Pick among interchangeable routes by timing them in the run.

`options[1]` is the default. A trial hands the options out in short alternating
blocks of `warmup + 1` uses until each has `samples` recorded timings, so a
transient or a stall in the first ticks lands on every option rather than on
one. The caller runs the returned option and reports its wall time with
`record!`, which discards the first `warmup` reports after each change of
option (first calls, cold caches), so each block records one timing.

A cost that cycles (a periodic tick on every second step) can lock onto blocks
of fixed length: one option is timed only on the heavy steps and the other only
on the light ones. `block_lengths` draws each block's length from that range,
using the trial's own generator seeded by `seed`, so no period divides the
blocks. Every report after the first `warmup` of a block is then a sample.

The decision compares medians, or, when `trim > 0`, means of the samples
without the share `trim` of each tail (at least one sample off each end once
there are 3): a median reports the light step when heavy steps are a minority,
while the trimmed mean still counts them and drops a lone stall. An alternative
replaces the default only if its estimate is at least `TRIAL_MARGIN` faster, and only if the saving over
`remaining` further uses repays its one-time cost, `hurdle[i]` seconds (zero by
default, `remaining` unknown by default). A near tie keeps the default: an
alternative such as a pool occupies other threads and adds wake-ups that the
per-call timing does not see, so it must win by a clear margin.

Conditions drift, so after `RECHECK_FIRST_USES` uses of the decision, and then
after twice as many each time the decision holds, the options are timed again
(a re-trial of `ceil(samples / 2)` fresh samples each) and the decision is made
by the same rule. A re-trial that changes the decision restarts the wait at
`RECHECK_FIRST_USES`. An option whose estimate in a re-trial exceeds
`RECHECK_CUTOFF` times the incumbent's is dropped from it. Worst case, with `n`
options, `q` re-trial samples and `w = warmup + 1`: a re-trial costs `q * w`
uses on each losing option (defaults `samples=5, warmup=2`, two options: 9
uses; with random blocks, as for GRAM with blocks `8:24` and `warmup=1`, a
re-check spends about 17 to 24 uses on the losing route, 25% to 37% of the
first 64-use interval), so the fraction of uses on a losing route is at most
`q * w / RECHECK_FIRST_USES` (9/64, 14%) in the first interval, halving with
each later one (7%, 3.5%, ...) while the decision holds. A route slower than
the cutoff costs one block (`w` uses) per re-trial. No re-check follows
`decide!`, and none follows a decision with a nonzero `hurdle`: the GRAM
isolated pool's build cost is sunk after a win, and flipping back and
forth would rebuild what the earned-start test paid for.
"""
mutable struct TimedChoice{T}
    options::Vector{T}
    samples::Vector{Vector{Float64}}
    decision::Union{Nothing, T}
    nsamples::Int
    warmup::Int
    skip::Int
    last::Union{Nothing, T}
    hurdle::Vector{Float64}
    remaining::Float64
    quota::Int               # samples wanted per option in the current trial
    cursor::Int              # option of the current block
    left::Int                # uses left in the current block
    dropped::Vector{Bool}    # re-trial only: option abandoned as too slow
    incumbent::Int           # re-trial only: index of the decision it checks, else 0
    incumbent_s::Float64     # re-trial only: that decision's median before the re-trial
    uses::Int                # uses handed out since the decision
    recheck_at::Int          # uses after which to re-trial; typemax when never
    interval::Int            # uses the next decision must hold before its re-trial
    block_lengths::UnitRange{Int}  # uses per block, drawn from this range
    rng::Random.Xoshiro      # the trial's own generator: draws nothing from the run's
    trim::Float64            # 0: compare medians; else means without this share of each tail
end

const TRIAL_SAMPLES = 3
const TRIAL_MARGIN = 0.10
# Uses of a decision before its first re-check, doubled each time: long enough
# that a re-trial is a small share of the run, short enough to catch a settled
# early transient within a typical solve.
const RECHECK_FIRST_USES = 64
# A route this many times slower than the incumbent cannot win, so a re-trial
# stops spending uses on it.
const RECHECK_CUTOFF = 4.0

function TimedChoice(options::AbstractVector{T}; samples::Int=TRIAL_SAMPLES, warmup::Int=0,
                     block_lengths::UnitRange{Int}=(warmup + 1):(warmup + 1), trim::Float64=0.0,
                     seed::Integer=0) where {T}
    rng = Random.Xoshiro(seed)
    return TimedChoice{T}(collect(options), [Float64[] for _ in options], nothing, samples, warmup, 0,
                          nothing, zeros(length(options)), Inf, samples, 1, rand(rng, block_lengths),
                          fill(false, length(options)), 0, NaN, 0, typemax(Int), RECHECK_FIRST_USES,
                          block_lengths, rng, trim)
end

_median(s) = sort(s)[cld(length(s), 2)]

function _trimmed_mean(s, trim)
    v = sort(s)
    # At least one sample off each tail, so a single compile or stall cannot set the estimate.
    k = length(v) >= 3 ? max(1, floor(Int, trim * length(v))) : 0
    return sum(@view v[(k + 1):(length(v) - k)]) / (length(v) - 2k)
end

_estimate(tc::TimedChoice, s) = tc.trim > 0 ? _trimmed_mean(s, tc.trim) : _median(s)
_block_length(tc::TimedChoice) = rand(tc.rng, tc.block_lengths)

_filled(tc::TimedChoice, i) = tc.dropped[i] || length(tc.samples[i]) >= tc.quota

function next_option(tc::TimedChoice)
    if tc.decision !== nothing
        tc.uses += 1
        tc.uses >= tc.recheck_at && _start_recheck!(tc)
        tc.decision === nothing || return tc.decision
    end
    all(i -> _filled(tc, i), eachindex(tc.options)) && return _decide!(tc)
    while tc.left == 0 || _filled(tc, tc.cursor)
        tc.cursor = tc.cursor % length(tc.options) + 1
        tc.left = _block_length(tc)
    end
    return tc.options[tc.cursor]
end

function _decide!(tc::TimedChoice)
    medians = [isempty(s) ? Inf : _estimate(tc, s) for s in tc.samples]
    best = length(medians) == 1 ? 1 : 1 + argmin(@view medians[2:end])
    # `hurdle == 0` is tested first because `0 * Inf` (nothing to repay, uses
    # unknown) is NaN.
    wins = best > 1 && medians[best] * (1 + TRIAL_MARGIN) <= medians[1] &&
        (tc.hurdle[best] == 0 || (medians[1] - medians[best]) * tc.remaining >= tc.hurdle[best])
    decision = wins ? tc.options[best] : tc.options[1]
    # A changed verdict means the workload moved (a phase of cheap ticks, say),
    # so check again soon: a doubled wait would hold this verdict into the next
    # phase. The RHS spin probe follows the same rule.
    changed = tc.incumbent != 0 && decision != tc.options[tc.incumbent]
    tc.interval = changed ? RECHECK_FIRST_USES : tc.interval
    tc.decision = decision
    tc.incumbent = 0
    tc.uses = 0
    tc.recheck_at = all(iszero, tc.hurdle) ? tc.interval : typemax(Int)
    tc.interval *= 2
    return tc.decision
end

function _start_recheck!(tc::TimedChoice)
    tc.incumbent = findfirst(==(tc.decision), tc.options)
    tc.incumbent_s = median_of(tc, tc.decision)
    foreach(empty!, tc.samples)
    fill!(tc.dropped, false)
    tc.quota = cld(tc.nsamples, 2)
    tc.decision = nothing
    tc.cursor = 1
    tc.left = _block_length(tc)
    tc.last = nothing
    return nothing
end

"""
    record!(tc, option, seconds)

Store one timing for `option`, unless it is one of the first `warmup` after a
change of option or `option` is not in the trial. Samples beyond the quota are
dropped, so the caller may report every use without checking whether the trial
is over.
"""
function record!(tc::TimedChoice, option, seconds::Real)
    i = findfirst(==(option), tc.options)
    i === nothing && return nothing
    option == tc.options[tc.cursor] && tc.left > 0 && (tc.left -= 1)
    if option != tc.last
        tc.last = option
        tc.skip = tc.warmup
    end
    if tc.skip > 0
        tc.skip -= 1
        return nothing
    end
    s = tc.samples[i]
    if length(s) < tc.quota
        push!(s, Float64(seconds))
        tc.incumbent != 0 && i != tc.incumbent && _drop_if_hopeless!(tc, i)
    end
    return nothing
end

function _drop_if_hopeless!(tc::TimedChoice, i)
    held = tc.samples[tc.incumbent]
    reference = isempty(held) ? tc.incumbent_s : _estimate(tc, held)
    tc.dropped[i] = _estimate(tc, tc.samples[i]) > RECHECK_CUTOFF * reference
    return nothing
end

"""
    median_of(tc, option) -> Float64

Median (trimmed mean when the trial trims) seconds recorded for `option`, or `NaN` if none.
"""
function median_of(tc::TimedChoice, option)::Float64
    s = tc.samples[findfirst(==(option), tc.options)]
    return isempty(s) ? NaN : _estimate(tc, s)
end

"""
    decided_median(tc) -> Float64

Median seconds of the option `tc` decided on, or `NaN` before the decision.
"""
decided_median(tc::TimedChoice)::Float64 =
    tc.decision === nothing ? NaN : median_of(tc, tc.decision)

"""
    decide!(tc, option)

End the trial on `option` without timing the rest, for a trial that is not worth
its cost.
"""
function decide!(tc::TimedChoice, option)
    tc.decision = option
    tc.incumbent = 0
    tc.recheck_at = typemax(Int)
    return tc
end

"""
    continued(donor) -> TimedChoice

A trial of the same options that goes on from where `donor` is, for a choice
whose conditions changed so little that what `donor` measured probably still
holds. A trial or re-check in progress keeps its samples and goes on: started
again at every change, it would never end when the changes come faster than it.
A verdict holds until `donor` would have re-checked it, at most
`RECHECK_FIRST_USES` uses from now.
"""
function continued(donor::TimedChoice)
    tc = deepcopy(donor)
    if tc.decision !== nothing && tc.recheck_at != typemax(Int)
        tc.recheck_at = clamp(donor.recheck_at - donor.uses, 1, RECHECK_FIRST_USES)
        tc.uses = 0
        tc.interval = 2 * RECHECK_FIRST_USES
    end
    return tc
end

"""
    seeded(options, decision; kwargs...) -> TimedChoice

A trial of `options` (keywords as for `TimedChoice`) that starts on `decision`
without timing anything, for a choice whose conditions changed from those of a
trial that already decided: the verdict is used at once and re-checked against
the other options after `RECHECK_FIRST_USES` uses, as a verdict of its own would be.
"""
function seeded(options::AbstractVector{T}, decision::T; kwargs...) where {T}
    tc = TimedChoice(options; kwargs...)
    tc.decision = decision
    tc.recheck_at = RECHECK_FIRST_USES
    tc.interval = 2 * RECHECK_FIRST_USES
    return tc
end

"""
    end_trial!(tc)

End a running trial on the samples it has: the quota drops to the fewest any live
option holds, so the next `next_option` decides by the usual rule (margin included).
For a trial that cannot repay what it would still spend.
"""
function end_trial!(tc::TimedChoice)
    tc.quota = minimum(length(tc.samples[i]) for i in eachindex(tc.options) if !tc.dropped[i])
    return tc
end

"""
    restart!(tc, options)

Discard the samples, decision and re-check schedule and time `options` afresh. Lets a route that
became available mid-run join a trial that has already decided.
"""
function restart!(tc::TimedChoice{T}, options::AbstractVector{T}) where {T}
    tc.options = collect(options)
    tc.samples = [Float64[] for _ in options]
    tc.hurdle = zeros(length(options))
    tc.decision = nothing
    tc.last = nothing
    tc.quota = tc.nsamples
    tc.dropped = fill(false, length(options))
    tc.incumbent = 0
    tc.cursor = 1
    tc.left = _block_length(tc)
    tc.uses = 0
    tc.recheck_at = typemax(Int)
    tc.interval = RECHECK_FIRST_USES
    return tc
end
