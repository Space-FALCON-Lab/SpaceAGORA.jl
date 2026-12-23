using Statistics: median

# Cost of starting and joining a threaded region, and the width model built on
# it. A region is a set of items run together; the model sees only its measured
# total serial work, its heaviest item and the widths allowed, never what the
# items compute.

# JULIA_THREAD_SLEEP_THRESHOLD (Julia manual, environment variables): how long
# a spinning thread waits for work before it sleeps; "infinite..." means never.
# The default is the runtime's, 100 us (DEFAULT_THREAD_SLEEP_THRESHOLD in
# src/options.h, read in src/scheduler.c).
const _DEFAULT_THREAD_SLEEP_NS = 100_000

function _thread_sleep_threshold_ns()::Int
    raw = lowercase(strip(get(ENV, "JULIA_THREAD_SLEEP_THRESHOLD", "")))
    isempty(raw) && return _DEFAULT_THREAD_SLEEP_NS
    startswith(raw, "infinite") && return 0
    n = tryparse(Int, raw)
    return n === nothing ? _DEFAULT_THREAD_SLEEP_NS : n
end

"""
    candidate_widths(budget::Integer) -> Vector{Int}

The widths a region may run at under `budget` threads: serial, each power of
two below the budget, and the budget itself.
"""
function candidate_widths(budget::Integer)::Vector{Int}
    budget = max(1, Int(budget))
    widths = Int[1]
    w = 2
    while w < budget
        push!(widths, w)
        w *= 2
    end
    budget > 1 && push!(widths, budget)
    return widths
end

"""
    WidthCost

Measured start-and-join cost of a region of `widths[i]` threads, in
nanoseconds: `warm_ns[i]` for a region that follows another closely,
`idle_ns[i]` for one that follows a gap of `idle_gap_ns` (long enough for the
workers to have gone to sleep). Serial width 1 is not stored; its cost is zero.
"""
struct WidthCost
    widths::Vector{Int}
    warm_ns::Vector{Float64}
    idle_ns::Vector{Float64}
    idle_gap_ns::Int
end

"""
    start_join_cost_ns(c::WidthCost, width; idle=false) -> Float64

`c(W)`: zero at width 1. A width the table does not hold takes the next wider
measured width's cost, so an unmeasured width is never made to look cheaper.
"""
function start_join_cost_ns(c::WidthCost, width::Integer; idle::Bool = false)::Float64
    width <= 1 && return 0.0
    isempty(c.widths) && return 0.0
    i = something(findfirst(>=(width), c.widths), length(c.widths))
    return (idle ? c.idle_ns : c.warm_ns)[i]
end

"""
    region_time_ns(work_ns, heaviest_ns, width, cost_ns) -> Float64

Predicted time of one region at `width`: `max(heaviest_ns, work_ns / width) +
cost_ns`. `work_ns` is the region's total serial work, `heaviest_ns` its
heaviest single item and `cost_ns` the start-and-join cost `c(width)`. The
heaviest item bounds the region from below at any width, so uneven items do not
look scalable.
"""
region_time_ns(work_ns::Real, heaviest_ns::Real, width::Integer, cost_ns::Real)::Float64 =
    max(Float64(heaviest_ns), Float64(work_ns) / width) + Float64(cost_ns)

"""
    best_width(work_ns, heaviest_ns, widths, cost) -> Int

The width in `widths` with the least predicted region time, where `cost(W)`
gives `c(W)`. A tie goes to the narrower width.
"""
function best_width(work_ns::Real, heaviest_ns::Real, widths, cost)::Int
    best, best_t = 0, Inf
    for w in sort(collect(Int, widths))
        t = region_time_ns(work_ns, heaviest_ns, w, cost(w))
        t < best_t && ((best, best_t) = (w, t))
    end
    return best
end

"""
    cannot_win(cost_ns, best_region_ns) -> Bool

Whether a width whose start-and-join cost is `cost_ns` can be skipped without a
trial: its region time is at least `cost_ns`, so it cannot beat a region time
of `best_region_ns` already measured (Kalinnik 2014). Needs `cost_ns` taken
after an idle gap when regions are spaced further apart than the gap, or the
bound is optimistic.
"""
cannot_win(cost_ns::Real, best_region_ns::Real)::Bool = cost_ns >= best_region_ns

# Samples per width of a back-to-back region. The median of 32 is steady to a
# few percent on a quiet machine and costs about a millisecond in all.
const _WIDTH_COST_SAMPLES = 32

# Samples per width after an idle gap; each needs its own gap, so this is what
# the measurement time scales with.
const _IDLE_SAMPLES = 5

# One near-empty region of `width` items on the pool and dispatch the callbacks
# use, timed in nanoseconds. Each item writes its own slot, so the work is the
# dispatch itself.
function _time_empty_region_ns(sink::Vector{Int}, width::Int)::Float64
    t0 = time_ns()
    threaded_foreach_persistent(:width_cost_probe, width, width;
        scheduler=:static, caller_share=true) do i
        @inbounds sink[i] = i
    end
    return Float64(time_ns() - t0)
end

"""
    measure_width_costs(budget::Integer) -> WidthCost

Time near-empty regions on the callback pool at each candidate width up to
`budget`. The warm cost is the median of repeated back-to-back regions. The idle
cost is the median of `_IDLE_SAMPLES` regions, each after sleeping for twice the
thread sleep threshold (100 us by default, so 200 us), floored at the warm cost.
`sleep` takes at least a millisecond in practice, so the time is about
`_IDLE_SAMPLES` milliseconds per width above 1 plus the warm samples.
"""
function measure_width_costs(budget::Integer)::WidthCost
    widths = filter(>(1), candidate_widths(budget))
    # Twice the threshold: the scheduler checks it only between spin polls, so
    # a gap of exactly the threshold can land on a worker still spinning.
    gap_ns = 2 * _thread_sleep_threshold_ns()
    sink = zeros(Int, max(1, maximum(widths; init=1)))
    warm = Float64[]
    idle = Float64[]
    for w in widths
        foreach(_ -> _time_empty_region_ns(sink, w), 1:4)
        push!(warm, median([_time_empty_region_ns(sink, w) for _ in 1:_WIDTH_COST_SAMPLES]))
        samples = map(1:_IDLE_SAMPLES) do _
            gap_ns > 0 && sleep(gap_ns / 1e9)
            _time_empty_region_ns(sink, w)
        end
        push!(idle, max(median(samples), warm[end]))
    end
    return WidthCost(widths, warm, idle, gap_ns)
end

# Per process, keyed by budget: the cost depends on the machine's threads, not
# on the run that asked.
const _width_cost_cache = Dict{Int, WidthCost}()
const _width_cost_lock = ReentrantLock()

"""
    width_costs(budget::Integer=effective_inner_thread_budget()) -> WidthCost

[`measure_width_costs`](@ref), measured once per process and budget.
"""
function width_costs(budget::Integer = effective_inner_thread_budget())::WidthCost
    lock(_width_cost_lock) do
        return get!(() -> measure_width_costs(budget), _width_cost_cache, Int(budget))
    end
end

"""
    format_width_cost(c::WidthCost) -> String

`"W:warm_ns:idle_ns"` entries joined by `;`, one per measured width, as the
telemetry snapshot carries them (a string, so the snapshot still serializes to
CSV).
"""
format_width_cost(c::WidthCost)::String =
    join(("$w:$(round(a; digits=0)):$(round(b; digits=0))"
          for (w, a, b) in zip(c.widths, c.warm_ns, c.idle_ns)), ";")
