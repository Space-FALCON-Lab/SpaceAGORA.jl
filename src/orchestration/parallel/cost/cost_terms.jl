# Machine-constant and contention types for the parallel planners.
#
# `ContentionInputs` holds what one warm RHS pass shows about how a workload
# scales; the native-lock width cap reads its lock occupancy.

"""
    ContentionInputs

What one warm RHS pass reveals about how this workload will behave under a
split, as opposed to how much work it contains.

It answers "how badly does this work scale", which needs different evidence
from how much work there is. It measures two of the mechanisms found to cap
thread scaling in this codebase:

- `alloc_bytes_per_pass` / `pass_ns`  allocation pressure. Shared-heap
                    allocation and the GC it drives are process-wide, which is
                    why separate processes escape a ceiling that more threads
                    only worsen. The measured contrast is stark and mechanical:
                    a vacuum constellation iterates a homogeneous effector
                    1-tuple and allocates 0 bytes per pass, while the same
                    physics plus atmosphere reaches tens of GiB over a solve and
                    inverts past four threads.
- `lock_*`          native-lock occupancy, read straight off the shared
                    GRAM/SPICE critical section. Unlike allocation this is
                    not a proxy: `lock_hold_ns` over the window is an Amdahl
                    serial fraction with a hard `1/rho` speedup ceiling, and
                    `lock_wait_ns / lock_hold_ns` reports whether the width in
                    use is already past what the lock admits.

`valid` is false when the warm pass could not be completed, in which case every
field is meaningless rather than zero -- a workload that allocates nothing and
one that could not be measured must not read the same.
"""
Base.@kwdef struct ContentionInputs
    alloc_bytes_per_pass::Float64 = 0.0
    pass_ns::Float64 = 0.0
    n_active_sats::Int = 0
    lock_acquisitions::Int64 = 0
    lock_hold_ns::Float64 = 0.0
    lock_wait_ns::Float64 = 0.0
    valid::Bool = false
end

"""
    alloc_bytes_per_second(ci) -> Float64

Allocation rate of one worker running this workload. Zero for an invalid or
zero-length measurement, never `Inf`: a caller sizing a width from this must get
"no pressure observed" rather than a poisoned number.
"""
@inline function alloc_bytes_per_second(ci::ContentionInputs)::Float64
    (ci.valid && ci.pass_ns > 0.0) || return 0.0
    return ci.alloc_bytes_per_pass * 1.0e9 / ci.pass_ns
end

"""
    lock_duty_cycle(ci, workers = 1) -> Float64

Fraction rho of available worker-time spent inside the native lock. `1/rho`
bounds achievable speedup at any width.
"""
@inline function lock_duty_cycle(ci::ContentionInputs, workers::Integer = 1)::Float64
    window = ci.pass_ns * max(1.0, Float64(workers))
    (ci.valid && window > 0.0) || return 0.0
    return clamp(ci.lock_hold_ns / window, 0.0, 1.0)
end

"""
    lock_wait_hold_ratio(ci) -> Float64

Time blocked outside the native lock against time spent inside it. Much greater
than one means the split is already wider than the lock admits, and the finding
needs no history to reach: it is visible in the window that measured it.
"""
@inline function lock_wait_hold_ratio(ci::ContentionInputs)::Float64
    (ci.valid && ci.lock_hold_ns > 0.0) || return 0.0
    return ci.lock_wait_ns / ci.lock_hold_ns
end

"""
    usl_speedup(α, β, k) -> Float64

Universal Scalability Law: `S(k) = k / (1 + α(k−1) + βk(k−1))`.

Two parameters rather than one because the measured curves do two different
things. `α` alone (Amdahl) can only saturate, and the workloads that matter here
do not saturate -- they **invert**: the aero RHS at N=1024 runs 4957 µs serial,
1637 at four threads and 4755 at twelve. Only a term that grows faster than the
worker count can bend a speedup curve back down, which is what `βk(k−1)` does,
and it puts the turning point at `k* = √((1−α)/β)` in closed form rather than
requiring that the inverting width have been measured.

Returns at least `1.0`: a plan can always decline to split, so a predicted
speedup below one means "do not widen", not "widening makes the work itself
slower".
"""
@inline function usl_speedup(alpha::Real, beta::Real, k::Integer)::Float64
    kf = Float64(max(1, k))
    kf <= 1.0 && return 1.0
    a = max(0.0, Float64(alpha))
    b = max(0.0, Float64(beta))
    denom = 1.0 + a * (kf - 1.0) + b * kf * (kf - 1.0)
    denom > 0.0 || return 1.0
    return max(1.0, kf / denom)
end

"""
    _fit_usl(workers, speedups) -> (alpha, beta)

Least-squares fit of `S(k) = k / (1 + α(k−1) + βk(k−1))` to a measured ladder.

Fitted in the linearised deficiency form rather than by nonlinear optimisation.
Rearranging gives `k/S(k) − 1 = α(k−1) + βk(k−1)`, and dividing by `(k−1)` makes
it a straight line in `k`:

    (k/S − 1)/(k − 1)  =  α  +  β·k

so `α` is the intercept and `β` the slope of an ordinary regression over the
rungs with `k > 1`. No solver, no starting guess, no convergence to check --
which matters because this runs inside the RHS width trial, where a fit that fails to
converge would have to be silently defaulted, and a silent default here reads as
"scales perfectly".

Both parameters are clamped at zero. A ladder can produce a small negative slope
from measurement noise, and a negative `β` would predict speedup rising without
bound.
"""
function _fit_usl(workers::Vector{Int}, speedups::Vector{Float64})::NTuple{2, Float64}
    xs = Float64[]
    ys = Float64[]
    for (w, s) in zip(workers, speedups)
        w > 1 || continue
        s > 0.0 || continue
        kf = Float64(w)
        deficiency = kf / s - 1.0
        push!(xs, kf)
        push!(ys, deficiency / (kf - 1.0))
    end
    isempty(xs) && return (0.0, 0.0)
    if length(xs) == 1
        # One rung cannot separate a serial fraction from a contention term.
        # Attribute it entirely to alpha, which is the conservative choice: it
        # saturates rather than inverting, so it never predicts a turning point
        # the ladder did not show.
        return (max(0.0, ys[1]), 0.0)
    end
    n = Float64(length(xs))
    sx = sum(xs); sy = sum(ys)
    sxx = sum(x -> x * x, xs); sxy = sum(i -> xs[i] * ys[i], eachindex(xs))
    denom = n * sxx - sx * sx
    if abs(denom) < 1e-12
        return (max(0.0, sy / n), 0.0)
    end
    beta = (n * sxy - sx * sy) / denom
    alpha = (sy - beta * sx) / n
    return (clamp(alpha, 0.0, 1.0), max(0.0, beta))
end
