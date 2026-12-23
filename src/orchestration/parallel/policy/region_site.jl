# The state one callback site keeps for its regions: what it has measured of
# its per-item work, and the trial that confirms the width model's choice for
# each item count.
#
# `keep_serial` marks a site whose items may queue on a lock the per-item time
# does not show (native GRAM on one shared instance). Its trial always times
# serial too, since the model, seeing only per-item work, predicts a threaded
# width that the lock can make slower than serial. `regions` counts the
# regions run serial and threaded, for the trace.
struct RegionSite
    work::ItemWork
    trials::Dict{Int, TimedChoice{Int}}
    keep_serial::Bool
    regions::Vector{Int}   # [serial, threaded]
end
RegionSite(work::ItemWork, trials::Dict{Int, TimedChoice{Int}}; keep_serial::Bool=false) =
    RegionSite(work, trials, keep_serial, [0, 0])
RegionSite(; keep_serial::Bool=false) = RegionSite(ItemWork(), Dict{Int, TimedChoice{Int}}(); keep_serial)

"""
    width_trial!(site, items, budget) -> TimedChoice{Int}

The trial between `predicted_widths` for a region of `items` items (and serial,
for a `keep_serial` site), one per item count since what a width saves depends
on how many items it splits. `options[1]` is the model's choice and a near tie
keeps it; a trial with one width is decided at once. Needs `site.work` ready.
"""
function width_trial!(site::RegionSite, items::Int, budget::Int)::TimedChoice{Int}
    return get!(site.trials, items) do
        widths = copy(predicted_widths(site.work, items, budget))
        site.keep_serial && 1 ∉ widths && push!(widths, 1)
        trial = TimedChoice(widths; samples=ITEM_WORK_SAMPLES, warmup=ITEM_WORK_WARMUP)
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
