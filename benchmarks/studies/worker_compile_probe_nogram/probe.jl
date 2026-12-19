# No-GRAM worker compile probe. Loads like a campaign worker (SpaceAGORA, SpaceAGORAEDG),
# then times each listed solve and its compile time; prints the final-state sha256.
# Usage, from the repository root: julia --project=. -t <n> benchmarks/studies/worker_compile_probe_nogram/probe.jl
#   ENV NLIST (default "4+4,4+4"), MISSION_S (default 120)
using SpaceAGORA, SpaceAGORAEDG, CSV, DataFrames, Distributed
SpaceAGORA.EDGServices.require_provider()
include(joinpath(@__DIR__, "campaign_sample.jl"))
out = mktempdir()
Base.cumulative_compile_timing(true)
for spec in split(get(ENV, "NLIST", "4+4,4+4"), ",")
    na, nv = parse.(Int, split(spec, "+"))
    warm = CampaignSolve(na, nv, 0, false, 1.0, parse(Float64, get(ENV, "MISSION_S", "120")), out)
    c0 = Base.cumulative_compile_time_ns()[1]
    t = @elapsed r = Base.invokelatest(warm, (0, 0))
    c1 = Base.cumulative_compile_time_ns()[1]
    println("$spec wall ", round(t, digits=2), " s compile ", round((c1 - c0) / 1e9, digits=2), " s naccept ", r.naccept, " sha ", r.final_state_sha256)
end
