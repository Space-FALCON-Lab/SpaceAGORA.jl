# One timed solve of the mixed-regime Mars constellation at a chosen size, with the
# Julia thread count the process was started with, for thread-scaling measurements.
#
#   julia --project=<env> -t <threads> thread_scaling.jl --n-aero=N --n-vac=M
#       [--arc-s=6000|full] [--sample=0] [--repeats=1] [--outdir=DIR]
#       [--save-steps=PATH] [--save-final=PATH] [--profile=PATH]
#       [--companions=0] [--links=on|off]
#
# Two untimed warm-ups run first: the 4 + 4 constellation through one full orbit,
# which compiles the code reached only inside an atmosphere pass, and a short
# vacuum coast of the measured constellation (WARMUP_ARC_S), which compiles what
# depends on its spacecraft count. --repeats=N times the solve N times in the same
# process, one row each, numbered in the repeat column.
# Then the real solve is timed and one row is appended to <outdir>/thread_scaling.csv:
# the size, thread count, arc, wall time, retcode, the integrator's step counts and
# the engine's own parallel decision (its policy telemetry snapshot, which
# run_simulation returns with `return_solver_metadata=true`). No results table or
# CSV of the run itself is written (`results=false`); the final state is checked
# instead, and its SHA-256 is recorded (final_state_sha256), so runs at different
# thread counts can be compared bit for bit. warmup_wall_s is the time of both warm-ups.
# --save-steps=PATH writes the (t, dt) of every accepted step of one more, untimed solve
# after the repeats (the timed solves keep no trajectory).
# --companions=N adds a companion trailing each of the first N aerobrakers and
# --links=on joins each pair by a laser link; the size columns count the aerobrakers
# and vacuum spacecraft only. --save-final=PATH writes the position and velocity of
# every spacecraft at the end of the last timed solve (compare_final_states.jl).
# --profile=PATH runs one more solve after the timed repeats under the sampling
# profiler and writes its flat report (most-sampled lines first) there.
#
# Default arc, 6000 s (ASSUMED): an orbit takes about 3 h and aerobraker 1 starts at
# apoapsis, so its periapsis pass is near 5400 s. 6000 s therefore contains every
# aerobraker whose nominal mean anomaly starts above about 160 degrees: aerobraker 1
# alone in the 4 + 4 scenario, about half of the aerobrakers when n-aero > 4 (they
# are spread over the whole orbit). The timed solve then includes atmosphere
# passes (GRAM density, energy-depletion guidance) and not only vacuum coasting.
# Wall times from a contended machine are not performance measurements.
using SpaceAGORA
using SpaceAGORAEDG
using CSV
using DataFrames
using LinearAlgebra
using Profile
using Statistics

const REPO_ROOT = normpath(joinpath(@__DIR__, "..", "..", ".."))

# GRAMSuite must be imported at top level before the scenario is included.
if !isdefined(SpaceAGORA, :GRAMSuite)
    SpaceAGORA.RuntimeServices._prepare_gramsuite_load_path!(joinpath(REPO_ROOT, "data", "GRAMSuite.jl"); prepend=true)
    @eval import GRAMSuite
end
SpaceAGORA.EDGServices.require_provider()

include(joinpath(@__DIR__, "scenario.jl"))
include(joinpath(@__DIR__, "metrics.jl"))
using .MarsMixedConstellation: build_scenario, set_gram_environment!
const DiscreteCallback = SpaceAGORA.SimulationEngine.DiscreteCallback

const WARMUP_ARC_S = 60.0   # ASSUMED: short; no aerobraker reaches its pass in it

# Fields of the engine's parallel-policy snapshot to record: the RHS execution plan
# the pre-solve calibration installed (source :cache or :sweep, mode, thread
# allotment, scheduler) and the last policy decision.
const POLICY_FIELDS = (:rhs_plan_source, :rhs_plan_mode, :rhs_plan_allotment, :rhs_plan_scheduler,
                       :last_source, :last_mode, :last_allotment, :last_use_threads,
                       :decisions_total, :threads_enabled_total)

function parse_arguments(args)
    opts = Dict("n-aero" => "", "n-vac" => "", "arc-s" => "6000", "sample" => "0", "repeats" => "1",
                "save-steps" => "", "save-final" => "", "profile" => "", "companions" => "0", "links" => "off",
                "outdir" => joinpath(REPO_ROOT, "output", "mars_mixed_regime_thread_scaling"))
    for a in args
        m = match(r"^--([a-z-]+)=(.*)$", a)
        (m === nothing || !haskey(opts, m[1])) && error("Unknown argument $a")
        opts[m[1]] = m[2]
    end
    (isempty(opts["n-aero"]) || isempty(opts["n-vac"])) && error("--n-aero and --n-vac are required")
    opts["links"] in ("on", "off") || error("--links must be on or off")
    return opts
end

# Mean specific orbital energy [J/kg] of the spacecraft at the end of the solve.
function mean_final_energy(sol, members, μ)
    isempty(members) && return NaN
    return mean(members) do i
        s = sol.u[end].sc[i]
        norm(s.vel)^2 / 2 - μ / norm(s.pos)
    end
end

function main(opts)
    n_aero, n_vac = parse(Int, opts["n-aero"]), parse(Int, opts["n-vac"])
    # full: the scenario's own arc (one orbit plus the aerobrakers' phase spread).
    arc_s = opts["arc-s"] == "full" ? nothing : parse(Float64, opts["arc-s"])
    sample = parse(Int, opts["sample"])
    companions, links = parse(Int, opts["companions"]), opts["links"] == "on"
    outdir = abspath(opts["outdir"])
    mkpath(outdir)
    set_gram_environment!()

    solve(mission_time_s; save_trajectory=false, extra_callbacks=()) = begin
        args, _, info = build_scenario(; n_aerobrakers=n_aero, n_vacuum=n_vac, sample_index=sample,
            companions=companions, links=links, mission_time_s=mission_time_s, results=false, results_directory=joinpath(outdir, "unused"))
        wall_s = @elapsed result = SpaceAGORA.run_simulation(args; return_solution=true, save_trajectory,
            return_solver_metadata=true, extra_callbacks)
        return result, wall_s, info
    end

    warmup_wall_s = @elapsed begin
        pass_args, _, _ = build_scenario(; n_aerobrakers=4, n_vacuum=4, companions=min(companions, 4), links=links, sample_index=sample, results=false,
            results_directory=joinpath(outdir, "unused"))
        SpaceAGORA.run_simulation(pass_args; return_solution=true, save_trajectory=false, return_solver_metadata=true)
        solve(WARMUP_ARC_S)
    end
    for repeat in 1:parse(Int, opts["repeats"])
        result, wall_s, info = solve(arc_s)

        sol, policy = result.solution, result.parallel_policy
        stat(name) = sol.stats === nothing || !hasproperty(sol.stats, name) ? missing : getproperty(sol.stats, name)
        μ = info.planet.μ
        aero = findall(info.aerobraker)
        vac = findall(.!info.aerobraker)
        nonfinite = count(i -> !all(isfinite, sol.u[end].sc[i].pos), eachindex(info.members))
        row = DataFrame(n_aero=n_aero, n_vac=n_vac, threads=Threads.nthreads(), arc_s=sol.t[end], repeat=repeat, wall_s=wall_s,
            retcode=result.retcode, solver_mode=result.solver_mode,
            nf=stat(:nf), naccept=stat(:naccept), nreject=stat(:nreject),
            n_nonfinite_final=nonfinite, companions=companions, links=opts["links"], final_state_sha256=final_state_sha256(sol), warmup_wall_s=warmup_wall_s,
            final_energy_aero_mean_jkg=mean_final_energy(sol, aero, μ),
            final_energy_vac_mean_jkg=mean_final_energy(sol, vac, μ))
        for name in POLICY_FIELDS
            row[!, name] = [policy === nothing ? missing : getproperty(policy, name)]
        end
        path = joinpath(outdir, "thread_scaling.csv")
        CSV.write(path, row; append=true, writeheader=!isfile(path))
        println(row)
        # --save-final=PATH: the last repeat's final position and velocity per spacecraft.
        if repeat == parse(Int, opts["repeats"]) && !isempty(opts["save-final"])
            mkpath(dirname(abspath(opts["save-final"])))
            CSV.write(opts["save-final"], final_state_table(sol, info.members))
        end
    end
    if !isempty(opts["save-steps"])
        # The steps come from one more, untimed solve of the same arc. A discrete
        # callback whose condition records the time and never fires sees each accepted
        # step once, so the solve keeps only its endpoints: storing the trajectory of
        # 1024 spacecraft over 1200 s ran out of 100 GB on trx50 (2026-12-18).
        times = Float64[]
        record = DiscreteCallback((u, t, integrator) -> (push!(times, t); false), integrator -> nothing;
            save_positions=(false, false))
        t0 = solve(arc_s; extra_callbacks=(record,))[1].solution.t[1]
        mkpath(dirname(abspath(opts["save-steps"])))
        CSV.write(opts["save-steps"], DataFrame(t=times, dt=diff([t0; times])))
    end
    if !isempty(opts["profile"])
        Profile.clear()
        Profile.@profile solve(arc_s)
        mkpath(dirname(abspath(opts["profile"])))
        open(opts["profile"], "w") do io
            Profile.print(io; format=:flat, sortedby=:count, mincount=50)
        end
    end
    return nothing
end

main(parse_arguments(ARGS))
