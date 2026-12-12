# ponytail: no re-trial after the decision. A run whose best route changes
# midway keeps the verdict from its first samples; the upgrade is a re-trial
# every K uses. There is also no cap on what a trial may cost: a trial runs real
# work whose result is bit-identical on every option, so a slow option only
# costs time, never correctness.
"""
    TimedChoice(options; samples=TRIAL_SAMPLES, warmup=0)

Pick among interchangeable routes by timing them in the run.

`options[1]` is the default. `next_option` hands out the default `samples`
times, then each alternative `samples` times, then the decision forever. The
caller runs the returned option and reports its wall time with `record!`, which
discards the first `warmup` reports after each change of option (first calls,
cold caches). An alternative replaces the default only if its median is at
least `TRIAL_MARGIN` faster, so timing noise cannot flip a tie, and only if the
saving over `remaining` further uses repays its one-time cost, `hurdle[i]`
seconds (zero by default, `remaining` unknown by default).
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
end

const TRIAL_SAMPLES = 3
const TRIAL_MARGIN = 0.10

TimedChoice(options::AbstractVector{T}; samples::Int=TRIAL_SAMPLES, warmup::Int=0) where {T} =
    TimedChoice{T}(collect(options), [Float64[] for _ in options], nothing, samples, warmup, 0,
                   nothing, zeros(length(options)), Inf)

_median(s) = sort(s)[cld(length(s), 2)]

function next_option(tc::TimedChoice)
    tc.decision === nothing || return tc.decision
    for (i, s) in enumerate(tc.samples)
        length(s) < tc.nsamples && return tc.options[i]
    end
    medians = _median.(tc.samples)
    best = length(medians) == 1 ? 1 : 1 + argmin(@view medians[2:end])
    # `hurdle == 0` is tested first because `0 * Inf` (nothing to repay, uses
    # unknown) is NaN.
    wins = best > 1 && medians[best] * (1 + TRIAL_MARGIN) <= medians[1] &&
        (tc.hurdle[best] == 0 || (medians[1] - medians[best]) * tc.remaining >= tc.hurdle[best])
    tc.decision = wins ? tc.options[best] : tc.options[1]
    return tc.decision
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
    if option != tc.last
        tc.last = option
        tc.skip = tc.warmup
    end
    if tc.skip > 0
        tc.skip -= 1
        return nothing
    end
    s = tc.samples[i]
    length(s) < tc.nsamples && push!(s, Float64(seconds))
    return nothing
end

"""
    median_of(tc, option) -> Float64

Median seconds recorded for `option`, or `NaN` if none.
"""
function median_of(tc::TimedChoice, option)::Float64
    s = tc.samples[findfirst(==(option), tc.options)]
    return isempty(s) ? NaN : _median(s)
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
decide!(tc::TimedChoice, option) = (tc.decision = option; tc)

"""
    restart!(tc, options)

Discard the samples and decision and time `options` afresh. Lets a route that
became available mid-run join a trial that has already decided.
"""
function restart!(tc::TimedChoice{T}, options::AbstractVector{T}) where {T}
    tc.options = collect(options)
    tc.samples = [Float64[] for _ in options]
    tc.hurdle = zeros(length(options))
    tc.decision = nothing
    tc.last = nothing
    return tc
end
