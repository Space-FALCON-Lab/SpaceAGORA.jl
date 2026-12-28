# The route and thread count of a whole solve, chosen while it runs.
#
# Timing one region cannot see what extra threads cost the rest of the code
# (a lower clock, more wake-ups), so the unit here is the accepted step. An arm
# is a route (index 1 is the one the solve starts on) and a thread count. The
# search runs short blocks of real steps, one arm each, always from the best arm
# so far to a challenger. Each pair of adjacent blocks gives a log ratio of
# step times between their arms, taken over the median steps of the same kind (a
# few steps in every block run something heavy and would swing a mean). A Gaussian
# process over the arms, smooth in log2 of the count, turns the ratios into an
# estimate of every arm's effect, with an error. The next challenger is the arm
# whose expected saving over the rest of the solve is largest for its cost, and
# the best arm runs instead while that saving per unit cost is below
# `SOLVE_WIDTH_KAPPA`, and the question is asked again after each block. Only an
# arm next to one that has run (same route and a neighboring count, or the same
# count on another route) is tried, and only an arm that has run can be the best,
# so that a count the smooth prior merely extrapolates to is never jumped to.
# Nothing here knows the engine: the caller supplies times and kinds, and runs
# each step on the arm the trial returns. How close it comes to the best fixed
# count is recorded in docs/contributing/parallel_internals.md.

# Constants are fixed once, for every case. Times are in seconds.
# A block runs this long (times a random factor in 0.7:1.3, so that no period of
# the run's own clocks divides it) after its settling steps.
const SOLVE_WIDTH_BLOCK_S = 0.040
# After a change of arm, steps are not samples until this much time and
# SOLVE_WIDTH_SETTLE_STEPS steps have passed: a switch costs a few milliseconds
# of cold threads and caches (laser-linked 8+8, 12 threads: 27% over settled on
# the first step after 6 -> 12, within 3% from the 11th).
const SOLVE_WIDTH_SETTLE_S = 0.012
const SOLVE_WIDTH_SETTLE_STEPS = 5
# A block needs this many samples, whatever its length, to give a ratio.
const SOLVE_WIDTH_MIN_SAMPLES = 6
# The best arm runs, with no challenger, when a try is worth less than this: its
# expected saving over the rest of the solve over its cost (a switch pair and the
# slower block), divided by the times the arm has been tried. Without the division
# arms that are nearly equal, which cost almost nothing to try, take all the trying,
# and an arm whose first look was unlucky never gets a second. It is asked again after
# every block. The cap below bounds what trying costs, not this.
const SOLVE_WIDTH_KAPPA = 1.0
# The same when the booked loss of trying passes this share of the projected
# solve. Time on an arm no measured ratio includes counts as lost whole, so a
# wrong estimate cannot cost more than this. A switch also slows a few steps past
# the settling ones, which are not booked, so 1% booked is up to about 1.5% real.
const SOLVE_WIDTH_CAP = 0.01
# With the cap reached nothing more is checked, so the solve stays only on an arm in at
# least this many ratios. One wild block can make an extreme count the best at that
# moment: replayed solves ended on 1 to 3 threads that way, 20% to 35% slower.
const SOLVE_WIDTH_CONFIRM = 4
# Arms closer than this (log ratio) are equal: telling them apart is not worth trying.
const SOLVE_WIDTH_EQUAL = 0.01
# An arm whose blocks give no ratio this many times (no step kind in common with
# the block before) is not tried again in this solve.
const SOLVE_WIDTH_MAX_MISSES = 3
# Prior of the arm effects (log step-time ratios): amplitude of the smooth part,
# its length in log2 of the count, a linear trend in log2 of the count, a trend
# in 1/count (the work shared out, which bends the curve at low counts), and the
# arm's own departure from all of these. Without its own part an arm next to the
# best is judged by the slow ones beyond it, whatever its own blocks measured.
# Arms on the same non-starting route also share an offset.
const SOLVE_WIDTH_SD = 0.12
const SOLVE_WIDTH_LENGTH = 2.5
const SOLVE_WIDTH_TREND = 0.1
const SOLVE_WIDTH_WORK_TREND = 0.1
const SOLVE_WIDTH_OWN = 0.04
# Noise of a block ratio before data, its weight in observations, and the point
# past which a residual is down-weighted instead of squared.
const SOLVE_WIDTH_NOISE = 0.25
const SOLVE_WIDTH_NOISE_WEIGHT = 3.0
# The noise is never taken below this. One level serves every pair, so many quiet
# pairs of two equal arms would else also make a third arm's single look seem sure:
# in 3 of 20 laser-linked solves the best count was dropped or left that way.
const SOLVE_WIDTH_NOISE_FLOOR = 0.15
const SOLVE_WIDTH_HUBER = 1.5
# The first block of the solve is not a reference (its steps are the warm-up
# of the solve itself): its samples are dropped.
const SOLVE_WIDTH_SKIP_BLOCKS = 1
# A drift added to every block difference (clocks and load move over the solve),
# its prior sd, independent of the arms.
const SOLVE_WIDTH_DRIFT = 0.1
# The cost of a switch before any is seen: this much for an up and a down
# together, worth one observation. It is then the mean of what the settling steps
# after each kind of switch cost over their kind's settled mean.
const SOLVE_WIDTH_SWITCH_PAIR_S = 0.005
# The trial's own generator never touches the run's.
const SOLVE_WIDTH_SEED = 20261225
# Steps in each block of a forced cycle, drawn at random.
const SOLVE_WIDTH_FORCED_STEPS = 8:24

const _SolveArm = NamedTuple{(:route, :count), Tuple{Int, Int}}

"""
    solve_width_counts(budget) -> Vector{Int}

The thread counts to search: the budget, its halvings down to 1, and the midpoint
of neighbors where it is a whole number (64 48 32 24 16 12 8 6 4 3 2 1).
"""
function solve_width_counts(budget::Int)
    halves = [budget]
    while halves[end] > 1
        push!(halves, halves[end] ÷ 2)
    end
    counts = copy(halves)
    for (a, b) in zip(halves, halves[2:end])
        iseven(a + b) && push!(counts, (a + b) ÷ 2)
    end
    return sort!(unique!(counts); rev=true)
end

"""
    SolveWidthTrial(budget; routes, counts, forced, seed)

Searches the arms (a route of `routes`, a count of `counts`) from route 1 at
`budget`. `observe!` takes the seconds of the step that just ran and returns the
index into `arms` of the arm for the next step. `forced` lists (route, count)
arms to cycle through, block by block, with no search (for measuring a switch's
cost).
"""
mutable struct SolveWidthTrial
    routes::Vector{Symbol}          # names of the routes, the starting one first
    arms::Vector{_SolveArm}
    prior::Matrix{Float64}
    prior_inv::Matrix{Float64}      # with the drift as one more unknown
    near::Matrix{Bool}              # arms that may be tried after one has run
    estimate::Vector{Float64}       # each arm's log step time effect
    covariance::Matrix{Float64}
    pair_a::Vector{Int}             # a measured ratio: step time of `b` over `a`, logged
    pair_b::Vector{Int}
    pair_y::Vector{Float64}
    rng::Random.Xoshiro
    trying::Bool
    current::Int                    # arm of the block in progress
    running::Int                    # arm of the next step
    best::Int                       # arm the latest decision started from
    tried::Vector{Bool}
    measured::Vector{Bool}          # some ratio includes the arm (the starting arm always counts)
    misses::Vector{Int}
    trial_s::Vector{Float64}        # seconds on the arm in blocks where it was not the best
    worst_challenger::Float64       # longest block on an arm other than the best, seconds; at least a planned one
    forced::Vector{Int}
    forced_at::Int
    block_left::Int
    # The block in progress.
    settle_s::Float64
    settle_steps::Int
    block_s::Float64
    elapsed::Float64
    steps_in_block::Int
    samples_in_block::Int
    switched::Bool
    sample::Dict{UInt64, Vector{Float64}}           # kind => log seconds
    settling::Vector{Tuple{UInt64, Float64}}
    blocks::Int
    previous_arm::Int               # 0 until a block past the skipped ones ends
    previous::Dict{UInt64, Vector{Float64}}
    kind_time::Dict{UInt64, Tuple{Int, Float64}}    # kind => (n, sum of seconds) over all samples
    # Cost of a switch to more and to fewer threads: (mean seconds, weight).
    up::Tuple{Float64, Float64}
    down::Tuple{Float64, Float64}
    steps::Int
    overhead_s::Float64             # what switches cost
    region_excess_s::Float64        # what regions trying their own widths on an arm cost, over that arm's step means
    switches::Int
    # What the latest step did that the arm cannot change: set by `note_region!`.
    kind::UInt64
    region_trying::Bool
    # The latest observed step, for the step log.
    last_kind::UInt64
    last_sampled::Bool
end

function SolveWidthTrial(budget::Int; routes::Vector{Symbol}=[:start], counts::AbstractVector{<:Integer}=solve_width_counts(budget),
                         forced::AbstractVector{Tuple{Int, Int}}=Tuple{Int, Int}[], seed::Integer=SOLVE_WIDTH_SEED)
    cs = sort!(unique!(vcat(budget, collect(Int, counts), last.(forced))); rev=true)
    arms = [_SolveArm((r, c)) for r in eachindex(routes) for c in cs]
    x = [log2(a.count) for a in arms]
    x0 = log2(budget)
    prior = [SOLVE_WIDTH_SD^2 * exp(-0.5 * ((x[i] - x[j]) / SOLVE_WIDTH_LENGTH)^2) +
             SOLVE_WIDTH_TREND^2 * (x[i] - x0) * (x[j] - x0) +
             SOLVE_WIDTH_WORK_TREND^2 * (budget / arms[i].count - 1) * (budget / arms[j].count - 1) +
             (arms[i].route == arms[j].route != 1 ? SOLVE_WIDTH_SD^2 : 0.0) + (i == j ? SOLVE_WIDTH_OWN^2 : 0.0)
             for i in eachindex(arms), j in eachindex(arms)]
    n = length(arms)
    fo = Int[findfirst(==(_SolveArm(f)), arms) for f in forced]
    half = SOLVE_WIDTH_SWITCH_PAIR_S / 2
    rank = [findfirst(==(a.count), cs) for a in arms]
    near = [arms[i].route == arms[j].route ? abs(rank[i] - rank[j]) <= 1 : rank[i] == rank[j]
            for i in eachindex(arms), j in eachindex(arms)]
    prior_inv = zeros(n + 1, n + 1)
    prior_inv[1:n, 1:n] = inv(prior)
    prior_inv[n+1, n+1] = 1 / SOLVE_WIDTH_DRIFT^2
    t = SolveWidthTrial(routes, arms, prior, prior_inv, near, zeros(n), copy(prior), Int[], Int[], Float64[],
                        Random.Xoshiro(seed), isempty(fo), 1, 1, 1, falses(n), falses(n), zeros(Int, n), zeros(n),
                        SOLVE_WIDTH_SETTLE_S + SOLVE_WIDTH_BLOCK_S, fo, 1, 0,
                        0.0, 0, 0.0, 0.0, 0, 0, false, Dict{UInt64, Vector{Float64}}(), Tuple{UInt64, Float64}[], 0, 0,
                        Dict{UInt64, Vector{Float64}}(), Dict{UInt64, Tuple{Int, Float64}}(), (half, 1.0), (half, 1.0),
                        0, 0.0, 0.0, 0, UInt64(0), false, UInt64(0), false)
    t.tried[1] = t.measured[1] = true
    if isempty(fo)
        _start_block!(t, 1, false)
    else
        t.current = t.running = fo[1]
        t.block_left = rand(t.rng, SOLVE_WIDTH_FORCED_STEPS)
    end
    return t
end

"""
    solve_width_finished(t) -> Bool

Whether the trial has been given up by the caller (`trying` cleared): the
per-step hook may stop calling `observe!`. The search itself never finishes, it
asks again after every block, and neither does a forced trial.
"""
solve_width_finished(t::SolveWidthTrial) = !t.trying && isempty(t.forced)

# Kind of a step: a hash of facts the arm cannot change. `note_region!` folds in
# each callback region the step ran (its source and the bit length of its item
# count), `observe!` the solver's force evaluations. A step in which a region was
# still `trying` its widths is no measurement of the arm.
function note_region!(t::SolveWidthTrial, source::Symbol, items::Int, trying::Bool=false)
    solve_width_finished(t) && return nothing
    t.region_trying |= trying
    t.kind = hash((source, 8 * sizeof(Int) - leading_zeros(items)), t.kind)
    return nothing
end

_normal_cdf(u) = 0.5 * (1 + erf(u / sqrt(2)))
_normal_pdf(u) = exp(-u * u / 2) / sqrt(2π)

# The arms' effects and their covariance from the measured ratios: a Gaussian
# prior, a Student-like noise level estimated from the residuals, and a Huber
# reweighting so that one stalled block does not move the estimate.
function _solve_width_posterior!(t::SolveWidthTrial)
    n, q = length(t.pair_y), length(t.arms)
    M = zeros(n, q + 1)
    M[:, q + 1] .= 1.0
    for j in 1:n
        M[j, t.pair_a[j]] = -1.0
        M[j, t.pair_b[j]] = 1.0
    end
    s0 = SOLVE_WIDTH_NOISE
    w = ones(n)
    v = s0^2
    for _ in 1:10
        C = inv(Symmetric(t.prior_inv + (M' * (w .* M)) / v))
        th = C * (M' * (w .* t.pair_y)) / v
        t.covariance, t.estimate = C[1:q, 1:q], th[1:q]
        r = t.pair_y - M * th
        s = sqrt((SOLVE_WIDTH_NOISE_WEIGHT * s0^2 + n * (1.4826 * median(abs.(r)))^2) / (SOLVE_WIDTH_NOISE_WEIGHT + n))
        w = [abs(x) <= SOLVE_WIDTH_HUBER * s ? 1.0 : SOLVE_WIDTH_HUBER * s / max(abs(x), 1e-9) for x in r]
        v = max(s, SOLVE_WIDTH_NOISE_FLOOR)^2
    end
    return nothing
end

# Begins a block on `arm`. A change of arm has settling steps first.
function _start_block!(t::SolveWidthTrial, arm::Int, switched::Bool)
    t.current = t.running = arm
    t.tried[arm] = true
    t.switched = switched
    t.settle_s = switched ? SOLVE_WIDTH_SETTLE_S : 0.0
    t.settle_steps = switched ? SOLVE_WIDTH_SETTLE_STEPS : 0
    t.block_s = SOLVE_WIDTH_BLOCK_S * (0.7 + 0.6 * rand(t.rng))
    t.elapsed = 0.0
    t.steps_in_block = t.samples_in_block = 0
    empty!(t.sample)
    empty!(t.settling)
    return nothing
end

# What the settling steps of the block that just ended cost over the settled
# steps of the same kinds in that block, taken into the mean for that direction
# of switch. Against steps of other arms, a slow arm would look costly to reach.
function _learn_switch_cost!(t::SolveWidthTrial, up::Bool)
    excess, known = 0.0, false
    for (k, m) in t.settling
        haskey(t.sample, k) || continue
        excess += m - exp(median(t.sample[k]))
        known = true
    end
    known || return nothing
    mean, weight = up ? t.up : t.down
    updated = ((mean * weight + max(excess, 0.0)) / (weight + 1), weight + 1)
    up ? (t.up = updated) : (t.down = updated)
    return nothing
end

# The ratio of the block that just ended to the one before it: kinds both ran,
# weighted by their mean time and the harmonic mean of their sample counts.
function _pair_blocks!(t::SolveWidthTrial)
    W = D = 0.0
    for (k, x) in t.sample
        haskey(t.previous, k) || continue
        y = t.previous[k]
        q = t.kind_time[k]
        w = q[2] / q[1] * 2 / (1 / length(x) + 1 / length(y))
        W += w
        D += w * (median(x) - median(y))
    end
    W > 0 || return false
    push!(t.pair_a, t.previous_arm); push!(t.pair_b, t.current); push!(t.pair_y, D / W)
    _solve_width_posterior!(t)
    for a in (t.previous_arm, t.current)
        t.measured[a] = true
        t.misses[a] = 0
    end
    return true
end

# The share of its time an arm loses against the best, by the latest estimate.
_loss_share(t::SolveWidthTrial, a::Int) = max(0.0, 1 - exp(t.estimate[t.best] - t.estimate[a]))

"""
    trying_cost(t) -> Float64

Estimated seconds lost to trying so far. Every block off the best arm counts at the
arm's share by the latest estimate or by the median of its own ratios, whichever is
larger: the prior shrinks a large ratio hard, and a step cost that jumped during one
block is not held against its arm for good. An arm with no ratio yet counts as lost whole.
"""
function trying_cost(t::SolveWidthTrial)
    cost = t.overhead_s + max(t.region_excess_s, 0.0)
    for a in eachindex(t.arms)
        t.trial_s[a] > 0 || continue
        own = [b == a ? y : -y for (o, b, y) in zip(t.pair_a, t.pair_b, t.pair_y) if a in (o, b)]
        cost += t.trial_s[a] * (isempty(own) ? 1.0 : max(_loss_share(t, a), 1 - exp(-median(own))))
    end
    return cost
end

# The best arm that enough ratios include, or the starting arm while there is none.
function _confirmed_best(t::SolveWidthTrial)::Int
    ratios(o) = count(==(o), t.pair_a) + count(==(o), t.pair_b)
    ratios(t.best) >= SOLVE_WIDTH_CONFIRM && return t.best
    known = filter(o -> ratios(o) >= SOLVE_WIDTH_CONFIRM, eachindex(t.arms))
    return isempty(known) ? 1 : argmin(o -> t.estimate[o], known)
end

# The next arm: back to the best before every challenger (its level is the local
# reference), else the challenger with the largest expected improvement over the
# rest of the solve per unit of cost and per look it has had, or the best again when
# none is worth it.
function _decide!(t::SolveWidthTrial, elapsed_s::Float64, progress::Float64)::Int
    rest = progress > 0 ? elapsed_s * (1 - progress) / progress : Inf
    t.best = 1
    if !isempty(t.pair_y)
        t.best = argmin(i -> t.measured[i] ? t.estimate[i] : Inf, eachindex(t.arms))
    end
    t.current != t.best && return t.best
    b = t.best
    pair_cost = t.up[1] + t.down[1]
    top, challenger = -Inf, 0
    for o in eachindex(t.arms)
        o == b && continue
        t.misses[o] < SOLVE_WIDTH_MAX_MISSES && any(z -> t.tried[z] && t.near[o, z], eachindex(t.arms)) || continue
        m = t.estimate[b] - t.estimate[o] - SOLVE_WIDTH_EQUAL
        se = sqrt(max(t.covariance[b, b] + t.covariance[o, o] - 2 * t.covariance[b, o], 1e-12))
        u = m / se
        improvement = se * _normal_pdf(u) + m * _normal_cdf(u)
        cost = pair_cost + (SOLVE_WIDTH_BLOCK_S + SOLVE_WIDTH_SETTLE_S) * _loss_share(t, o)
        looks = (count(==(o), t.pair_a) + count(==(o), t.pair_b)) / 2
        value = improvement * rest / cost / max(looks, 1.0)
        value > top && ((top, challenger) = (value, o))
    end
    # The cap is kept before the next challenger, which may cost as much as the costliest so far (a whole
    # block before the first), so a solve under about 5 s cannot afford to try one. The
    # projection leaves out what trying has lost: early on, a slow arm's block would else inflate it.
    spent = trying_cost(t)
    projected = progress > 0 ? max(elapsed_s - spent, 0.0) / progress : Inf
    capped = spent + t.worst_challenger > SOLVE_WIDTH_CAP * projected
    capped && return t.best = _confirmed_best(t)
    return challenger == 0 || top < SOLVE_WIDTH_KAPPA ? b : challenger
end

function _end_block!(t::SolveWidthTrial, elapsed_s::Float64, progress::Float64)
    a = t.current
    t.blocks += 1
    if t.blocks <= SOLVE_WIDTH_SKIP_BLOCKS
        _start_block!(t, a, false)
        return nothing
    end
    t.switched && _learn_switch_cost!(t, t.arms[a].count > t.arms[t.previous_arm].count)
    if t.previous_arm != 0 && t.previous_arm != a
        _pair_blocks!(t) || (t.misses[a] += 1)
    end
    if a != t.best
        t.worst_challenger = max(t.worst_challenger, t.elapsed)
        t.trial_s[a] += t.elapsed
    end
    t.sample, t.previous = t.previous, t.sample
    t.previous_arm = a
    next = _decide!(t, elapsed_s, progress)
    if next != a
        up = t.arms[next].count > t.arms[a].count
        t.overhead_s += (up ? t.up : t.down)[1]
        t.switches += 1
    end
    _start_block!(t, next, next != a)
    return nothing
end

# One accepted step that ran on `t.running`: `seconds` is its wall time without
# garbage collection, `sample` is false for a step that is not a measurement
# (the first of the solve), `forces` the solver's force evaluations during it.
# `elapsed_s` and `progress` (share of the time span done) project the time left.
# Returns the arm (an index into `t.arms`) for the next step.
function observe!(t::SolveWidthTrial, seconds::Float64; forces::Int=0, sample::Bool=true,
                  elapsed_s::Float64=0.0, progress::Float64=0.0)::Int
    kind = hash(forces, t.kind)
    t.kind = UInt64(0)
    region_trying, t.region_trying = t.region_trying, false
    t.last_kind = kind
    t.last_sampled = false
    t.steps += 1
    if !isempty(t.forced)
        t.block_left -= 1
        t.block_left > 0 && return t.running
        t.forced_at = t.forced_at % length(t.forced) + 1
        t.block_left = rand(t.rng, SOLVE_WIDTH_FORCED_STEPS)
        next = t.forced[t.forced_at]
        return t.running = next
    end
    t.trying || return t.running
    if sample && !region_trying
        if t.elapsed >= t.settle_s && t.steps_in_block >= t.settle_steps
            t.last_sampled = true
            t.samples_in_block += 1
            push!(get!(Vector{Float64}, t.sample, kind), log(seconds))
            n, s = get(t.kind_time, kind, (0, 0.0))
            t.kind_time[kind] = (n + 1, s + seconds)
        elseif t.switched
            push!(t.settling, (kind, seconds))
        end
    end
    # A region that tries its widths again on another arm costs time that a solve at
    # the starting arm would not pay: what the steps took over their kinds' means is lost.
    # Signed, as noise alone would else add up: 6 s over a 108 s Mars solve that lost 0.6 s.
    if region_trying && t.current != 1 && haskey(t.kind_time, kind)
        n, s = t.kind_time[kind]
        t.region_excess_s += seconds - s / n
    end
    t.elapsed += seconds
    t.steps_in_block += 1
    # No challenger while a region tries its options on the best arm: the challenger
    # would go on with that trial, whose steps are no samples, and give no ratio.
    region_trying && t.current == t.best && return t.running
    # A challenger's block ends at four times the length even without enough samples:
    # a slow or unmatched arm must not hold the solve for the minimum.
    full = t.elapsed >= t.settle_s + t.block_s && t.samples_in_block >= SOLVE_WIDTH_MIN_SAMPLES
    if full || (t.current != t.best && t.elapsed >= t.settle_s + 4 * t.block_s)
        _end_block!(t, elapsed_s, progress)
    end
    return t.running
end
