# One solve of the mixed-regime constellation campaign, as a callable that
# run_monte_carlo can ship to process workers: the whole constellation of a sample
# (job unit 0) or one spacecraft of it flown alone (unit k). Included by
# run_campaign.jl on the coordinator and on every worker, after GRAMSuite and
# SpaceAGORAEDG are loaded there.
include(joinpath(@__DIR__, "scenario.jl"))
include(joinpath(@__DIR__, "metrics.jl"))
using .MarsMixedConstellation: build_scenario, set_gram_environment!, N_SPACECRAFT
import Distributed

struct CampaignSolve
    n_orbits::Float64
    smoke_s::Union{Nothing, Float64}   # shortens the arc, for smoke tests
    outdir::String
end

# Row of one solve: per-spacecraft energy change across the pass (apoapsis to
# apoapsis) and minimum altitude, indexed by spacecraft number (NaN for spacecraft
# the solve did not fly). The solve's results table is deleted once summarized.
function (c::CampaignSolve)(job::Tuple{Int, Int})
    sample, unit = job
    members = unit == 0 ? collect(1:N_SPACECRAFT) : [unit]
    set_gram_environment!()
    dir = joinpath(c.outdir, "results", "sample$(sample)_$(unit == 0 ? "constellation" : "sc$unit")_w$(Distributed.myid())")
    args, fields, info = build_scenario(; sample_index=sample, n_orbits=c.n_orbits, spacecraft=members,
        mission_time_s=c.smoke_s, results_directory=dir)
    wall_s = @elapsed sol = SpaceAGORA.run_simulation(args; save_fields=fields, return_solution=true, save_trajectory=false)
    df = CSV.read(joinpath(dir, "simulation_results.csv"), DataFrame)
    dE = fill(NaN, N_SPACECRAFT)
    min_alt_m = fill(NaN, N_SPACECRAFT)
    for (j, k) in enumerate(members)
        m = pass_metrics(df, j, info.planet, info.ei_m)
        dE[k], min_alt_m[k] = m.dE, m.min_alt_m
    end
    rm(dir; recursive=true)
    return (sample=sample, unit=unit, retcode=string(sol.retcode), sim_time_s=df.time[end], wall_s=wall_s,
            dE=dE, min_alt_m=min_alt_m)
end
