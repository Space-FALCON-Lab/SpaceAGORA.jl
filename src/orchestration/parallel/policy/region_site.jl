# The state one callback site keeps for its regions: what it has measured of
# its per-item work, and the trial that confirms the width model's choice for
# each item count.
struct RegionSite
    work::ItemWork
    trials::Dict{Int, TimedChoice{Int}}
end
RegionSite() = RegionSite(ItemWork(), Dict{Int, TimedChoice{Int}}())

"""
    width_trial!(site, items, budget) -> TimedChoice{Int}

The trial between `predicted_widths` for a region of `items` items, one per
item count since what a width saves depends on how many items it splits.
`options[1]` is the model's choice and a near tie keeps it; a trial with one
width is decided at once. Needs `site.work` ready.
"""
function width_trial!(site::RegionSite, items::Int, budget::Int)::TimedChoice{Int}
    return get!(site.trials, items) do
        widths = predicted_widths(site.work, items, budget)
        trial = TimedChoice(copy(widths); samples=ITEM_WORK_SAMPLES, warmup=ITEM_WORK_WARMUP)
        length(widths) == 1 && decide!(trial, widths[1])
        trial
    end
end

# For a caller outside a run: nothing is measured or confirmed, and the policy
# decides as it did before sites measured their work.
const NO_REGION_SITE = RegionSite(NO_ITEM_WORK, Dict{Int, TimedChoice{Int}}())
