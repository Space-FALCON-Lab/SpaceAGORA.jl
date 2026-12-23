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
model only orders the options (`predicted_widths`). It is timed as the GRAM
route trial is (random blocks of 8 to 24 regions, trimmed means),
drops a clear loser early (`DROP_BLOCKS`), and stops trying options once its
cost outgrows the saving the remaining regions could bring, which the runner
keeps up to date in `trial.remaining`. A region with one possible width is
decided at once. Needs `site.work` ready.
"""
function width_trial!(site::RegionSite, items::Int, budget::Int)::TimedChoice{Int}
    return get!(site.trials, items) do
        widths = copy(predicted_widths(site.work, items, budget))
        # The GRAM route trial's blocks, warm-up and trim; its 32 samples would end
        # in two or three blocks, before a loser can be dropped at DROP_BLOCKS, so
        # the quota is that many of the longest blocks.
        blocks, warmup = 8:24, 1
        trial = TimedChoice(widths; samples=DROP_BLOCKS * (last(blocks) - warmup), warmup, block_lengths=blocks,
                            trim=0.03, seed=items, drop_blocks=DROP_BLOCKS)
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
