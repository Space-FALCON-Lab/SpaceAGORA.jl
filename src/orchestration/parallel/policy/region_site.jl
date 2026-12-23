# The state one callback site keeps for its regions: what it has measured of
# its per-item work, and the trial that picks the width for each item count.
# `regions` counts the regions run serial and threaded, for the trace.
struct RegionSite
    work::ItemWork
    trials::Dict{Int, TimedChoice{Int}}
    regions::Vector{Int}   # [serial, threaded]
end
RegionSite(work::ItemWork, trials::Dict{Int, TimedChoice{Int}}) = RegionSite(work, trials, [0, 0])
RegionSite() = RegionSite(ItemWork(), Dict{Int, TimedChoice{Int}}())

"""
    width_trial!(site, items, budget) -> TimedChoice{Int}

The trial among every width a region of `items` items may run at, one per item
count since what a width saves depends on how many items it splits.
`options[1]` is the width the model predicts best and a near tie keeps it; the
model only orders the options (`predicted_widths`). A region with one possible
width is decided at once. Needs `site.work` ready.
"""
function width_trial!(site::RegionSite, items::Int, budget::Int)::TimedChoice{Int}
    return get!(site.trials, items) do
        widths = copy(predicted_widths(site.work, items, budget))
        # 8 samples in random blocks of 2 to 6 uses, the first of each block
        # discarded, and the mean without the highest and lowest sample (a trim
        # of 1/8 of 8). Chosen on a replay of logged Mars 8-thread control
        # ticks: it found width 2 in 300 of 300 draws on the busy key, and a
        # 500 ms stall did not change the pick.
        trial = TimedChoice(widths; samples=8, warmup=1, block_lengths=2:6, trim=0.125, seed=items)
        length(widths) == 1 && decide!(trial, widths[1])
        trial
    end
end

# For a caller outside a run: nothing is measured or confirmed, and the policy
# decides as it did before sites measured their work.
const NO_REGION_SITE = RegionSite(NO_ITEM_WORK, Dict{Int, TimedChoice{Int}}())

"""
    format_region_site(name, site) -> String

One trace line: the regions run serial and threaded, and for each item count
the trial's width (`?` while it is still timing).
"""
function format_region_site(name, site::RegionSite)::String
    counts = join(("$n=$(t.decision === nothing ? "?" : t.decision)" for (n, t) in sort!(collect(site.trials); by=first)), " ")
    return "$name: serial $(site.regions[1]), threaded $(site.regions[2])" *
           (isempty(counts) ? "" : "; width by item count: $counts") *
           (item_work_ready(site.work) ? "" : "; work not yet measured")
end
