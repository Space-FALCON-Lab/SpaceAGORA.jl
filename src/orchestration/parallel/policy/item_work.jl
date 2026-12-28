using Statistics: median

# What a callback site has measured of its own per-item work, and the widths the
# width model predicts from it. The model sees only these numbers, never what
# the items compute.

# Recorded regions kept before the model is used, and the first regions
# dropped as warm-up: the samples and warmup of a control-tick trial. Compiling
# lands in the warm-up regions, and the median of the rest ignores one stall.
const ITEM_WORK_SAMPLES = 5
const ITEM_WORK_WARMUP = 2

"""
    ItemWork()

Per-item time of one callback site's regions, measured as they run: the mean
and the heaviest item of each of the first `ITEM_WORK_SAMPLES` regions after
`ITEM_WORK_WARMUP`. `item_ns` is the scratch each item writes its own time to,
so any thread may fill it.
"""
mutable struct ItemWork
    mean_ns::Vector{Float64}
    max_ns::Vector{Float64}
    seen::Int
    item_ns::Vector{Float64}
    # `predicted_widths` of the last `(items, budget)` asked, so a callback that
    # decides at every step allocates nothing once the work is measured.
    widths::Vector{Int}
    widths_items::Int
    widths_budget::Int
end
ItemWork() = ItemWork(Float64[], Float64[], 0, Float64[], Int[], 0, 0)

# For a caller with nothing to measure (no run). It is never ready, and the
# sites skip timing it, so it is never written.
const NO_ITEM_WORK = ItemWork()

item_work_ready(w::ItemWork)::Bool = length(w.mean_ns) >= ITEM_WORK_SAMPLES

# Room for the times of `n` items; call before the region starts.
@inline function item_ns_scratch!(w::ItemWork, n::Int)::Vector{Float64}
    length(w.item_ns) < n && resize!(w.item_ns, n)
    return w.item_ns
end

"""
    record_item_work!(w, n)

Take the times of items `1:n` that a region left in `w.item_ns`.
"""
function record_item_work!(w::ItemWork, n::Int)::Nothing
    w.seen += 1
    (w.seen <= ITEM_WORK_WARMUP || item_work_ready(w) || n < 1) && return nothing
    total, heaviest = 0.0, 0.0
    @inbounds for i in 1:n
        total += w.item_ns[i]
        heaviest = max(heaviest, w.item_ns[i])
    end
    push!(w.mean_ns, total / n)
    push!(w.max_ns, heaviest)
    w.widths_items = 0
    return nothing
end

"""
    predicted_widths(w::ItemWork, items, budget) -> Vector{Int}

Every width a region of `items` items may run at under `budget` threads
(`candidate_widths`: serial, each power of two, and the widest), ordered by the
time the width model predicts from the work `w` has measured, best first, ties
to the narrower. The model only orders: its start-and-join cost cannot see
contention with other threads (the RHS spinners, a lock), so it never rules a
width out, and the trial times them. The start-and-join cost is the one after an
idle gap, since callbacks are spaced by whole steps. The vector is reused; do
not keep it.
"""
function predicted_widths(w::ItemWork, items::Int, budget::Int)::Vector{Int}
    items == w.widths_items && budget == w.widths_budget && return w.widths
    mean_ns = median(w.mean_ns)
    heaviest_ns = max(median(w.max_ns), mean_ns)
    costs = width_costs(budget)
    record_width_cost!(costs)
    time_at(width) = region_time_ns(mean_ns * items, heaviest_ns, width, start_join_cost_ns(costs, width; idle=true))
    w.widths = sort!(candidate_widths(min(budget, items)); by=width -> (time_at(width), width))
    w.widths_items, w.widths_budget = items, budget
    return w.widths
end
