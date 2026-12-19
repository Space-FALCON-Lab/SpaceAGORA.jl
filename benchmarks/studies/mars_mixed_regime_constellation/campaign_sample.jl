# One solve of the mixed-regime constellation campaign, as a callable that
# run_monte_carlo can ship to process workers: the whole constellation of a sample
# (job unit 0) or one spacecraft of it flown alone (unit k). Included by
# run_campaign.jl on the coordinator and on every worker, after GRAMSuite and
# SpaceAGORAEDG are loaded there.
include(joinpath(@__DIR__, "scenario.jl"))
include(joinpath(@__DIR__, "metrics.jl"))
using .MarsMixedConstellation: build_scenario, set_gram_environment!, release_gram_model!
import Distributed

struct CampaignSolve
    n_aerobrakers::Int
    n_vacuum::Int
    companions::Int
    links::Bool
    n_orbits::Float64
    smoke_s::Union{Nothing, Float64}   # shortens the arc, for smoke tests
    outdir::String
end

# Row of one solve: per-spacecraft energy change across the pass (apoapsis to
# apoapsis) and minimum altitude, indexed by spacecraft number (NaN for spacecraft
# the solve did not fly). The solve's results table is deleted once summarized.
function (c::CampaignSolve)(job::Tuple{Int, Int})
    sample, unit = job
    # Storm diagnostics (study runs only): per-collection lines from every process.
    get(ENV, "MARS_STUDY_GC_LOG", "0") == "1" && !GC.logging_enabled() && GC.enable_logging(true)
    n_total = c.n_aerobrakers + c.n_vacuum + c.companions
    members = unit == 0 ? collect(1:n_total) : [unit]
    set_gram_environment!()
    dir = joinpath(c.outdir, "results", "sample$(sample)_$(unit == 0 ? "constellation" : "sc$unit")_w$(Distributed.myid())")
    args, fields, info = build_scenario(; n_aerobrakers=c.n_aerobrakers, n_vacuum=c.n_vacuum, companions=c.companions, links=c.links, sample_index=sample, n_orbits=c.n_orbits, spacecraft=members,
        mission_time_s=c.smoke_s, diagnostics=false, results_directory=dir)
    # GC is stop-the-world, so the process's GC time during the solve is the time
    # this solve was paused, whichever thread collected.
    sol, wall_s, gc_s = try
        t0, gc0 = time_ns(), Base.gc_time_ns()
        s = SpaceAGORA.run_simulation(args; save_fields=fields, return_solution=true, save_trajectory=false)
        (s, (time_ns() - t0) / 1e9, (Base.gc_time_ns() - gc0) / 1e9)
    finally
        # Unreferenced, the model's native atmosphere is collected by the
        # run_simulation calls that follow.
        release_gram_model!(sample)
    end
    df = CSV.read(joinpath(dir, "simulation_results.csv"), DataFrame)
    dE = fill(NaN, n_total)
    min_alt_m = fill(NaN, n_total)
    for (j, k) in enumerate(members)
        m = energy_change(df, j, info.planet.μ)
        dE[k], min_alt_m[k] = m.dE, m.min_alt_m
    end
    # Best effort: on Expanse's NFS home the delete can fail with ENOTEMPTY while a
    # just-closed file is still being released (E2 job 56567767 lost 1,965 of 2,048
    # finished samples to it), and a leftover directory must not drop the sample.
    try
        rm(dir; recursive=true)
    catch err
        @warn "Could not remove $dir; the sample is kept" exception=err
    end
    return (sample=sample, unit=unit, retcode=string(sol.retcode), sim_time_s=df.time[end], wall_s=wall_s, gc_s=gc_s,
            dE=dE, min_alt_m=min_alt_m, final_state_sha256=final_state_sha256(sol),
            naccept=sol.stats.naccept, nf=sol.stats.nf, nreject=sol.stats.nreject,
            final_states=final_state_table(sol, members))
end
