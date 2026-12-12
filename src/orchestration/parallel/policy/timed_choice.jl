# ponytail: no re-trial after the decision. A run whose best route changes
# midway keeps the verdict from its first samples; the upgrade is a re-trial
# every K uses. There is also no cap on what a trial may cost: a trial runs real
# work whose result is bit-identical on every option, so a slow option only
# costs time, never correctness.
"""
    TimedChoice(options)

Pick among interchangeable routes by timing them in the run.

`options[1]` is the default. `next_option` hands out the default
`TRIAL_SAMPLES` times, then each alternative `TRIAL_SAMPLES` times, then the
decision forever. The caller runs the returned option and reports its wall time
with `record!`. An alternative replaces the default only if its median is at
least `TRIAL_MARGIN` faster, so timing noise cannot flip a tie.
"""
mutable struct TimedChoice{T}
    options::Vector{T}
    samples::Vector{Vector{Float64}}
    decision::Union{Nothing, T}
end

const TRIAL_SAMPLES = 3
const TRIAL_MARGIN = 0.10

TimedChoice(options::AbstractVector{T}) where {T} =
    TimedChoice{T}(collect(options), [Float64[] for _ in options], nothing)

function next_option(tc::TimedChoice)
    tc.decision === nothing || return tc.decision
    for (i, s) in enumerate(tc.samples)
        length(s) < TRIAL_SAMPLES && return tc.options[i]
    end
    medians = [sort(s)[cld(TRIAL_SAMPLES, 2)] for s in tc.samples]
    best = length(medians) == 1 ? 1 : 1 + argmin(@view medians[2:end])
    tc.decision = medians[best] * (1 + TRIAL_MARGIN) <= medians[1] ? tc.options[best] : tc.options[1]
    return tc.decision
end

"""
    record!(tc, option, seconds)

Store one timing for `option`. Samples beyond the trial's quota are dropped, so
the caller may report every use without checking whether the trial is over.
"""
function record!(tc::TimedChoice, option, seconds::Real)
    s = tc.samples[findfirst(==(option), tc.options)]
    length(s) < TRIAL_SAMPLES && push!(s, Float64(seconds))
    return nothing
end

"""
    decided_median(tc) -> Float64

Median seconds of the option `tc` decided on, or `NaN` before the decision.
"""
function decided_median(tc::TimedChoice)::Float64
    tc.decision === nothing && return NaN
    s = tc.samples[findfirst(==(tc.decision), tc.options)]
    return sort(s)[cld(length(s), 2)]
end

"""
    restart!(tc, options)

Discard the samples and decision and time `options` afresh. Lets a route that
became available mid-run join a trial that has already decided.
"""
function restart!(tc::TimedChoice{T}, options::AbstractVector{T}) where {T}
    tc.options = collect(options)
    tc.samples = [Float64[] for _ in options]
    tc.decision = nothing
    return tc
end
