# Monte Carlo campaign of the mixed-regime Mars constellation through SpaceAGORA's
# run_monte_carlo.
#
#   julia --project=<env> -t <threads> run_campaign.jl [--samples=1:16] [--orbits=1]
#       [--n-aero=4] [--n-vac=4] [--companions=0] [--links=on|off] [--mode=constellation|separate] [--workers=0]
#       [--smoke=SECONDS] [--outdir=DIR] [--no-warmup] [--route=auto|threads] [--plan=KEY]
#       [--worker-threads=1] [--worker-start=early|campaign] [--early-pool=on|off]
#
# constellation: one solve of the n-aero + n-vac spacecraft (8 by default) per
# sample. separate: each spacecraft of each sample as its own one-spacecraft solve,
# n-aero + n-vac + companions solves per sample (same initial conditions, GRAM seed and
# physics, per check (e) of run_pilot.jl). --companions=N adds a companion trailing
# each of the first N aerobrakers; --links=on joins each pair by a laser link
# (constellation mode only: a separate solve has no partner). --workers=W starts W process workers
# (--threads=1 each, as SpaceAGORA's pool does) and declares the workload to the
# planner; the planner then chooses threads or the process pool itself. The route
# it chose, the coordinator's thread count and the total wall time print at the
# end and go to campaign_summary.txt. One row per solve goes to campaign_results.csv.
# The planner's features come from a probe configuration of the study itself
# (campaign_route_features(args; ...)), so gram_lock_bound is what the library and
# SPACEAGORA_GRAM_LOCK_SCOPE give: false under LOCK_SCOPE=model with thread-safe
# libGRAM, true otherwise (the process route). --route=threads forces the plan
# threads@w<coordinator threads> and fails the run if it did not run on threads;
# --plan=KEY forces any campaign plan key (threads@w8, process@w32+l4).
# --worker-threads=T starts each process worker with T threads, a processes x
# threads hybrid: the pool then runs T samples at once on every worker.
# --worker-start=campaign (with --workers>=1) starts the workers and loads the study on
# them just before run_monte_carlo, with no worker warm-up, so each compiles on its
# first samples, as the router's own cold start does; early (the default) starts
# and warms them at the top. --early-pool=on (with --workers=0) calls
# start_campaign_pool right after the GRAM environment is set, so the router's pool
# starts at once; off lets run_monte_carlo start it. With --workers=0 and no --plan the
# coordinator skips its own warm-up (the router picks the layout, as in a default script).
# campaign_call_wall_s is the wall time of the campaign call: from just before
# prepare_workers! (--worker-start=campaign) or run_monte_carlo to its return.
# Each worker the script starts, and the coordinator of a hand-set or forced layout,
# run one short untimed solve first (--no-warmup skips it), so compilation is not in
# the timed campaign.
using SpaceAGORA
using SpaceAGORAEDG
using CSV
using DataFrames
using Distributed
using Printf

const REPO_ROOT = normpath(joinpath(@__DIR__, "..", "..", ".."))
# GRAMSuite must be imported at top level before the scenario is included.
if !isdefined(SpaceAGORA, :GRAMSuite)
    SpaceAGORA.RuntimeServices._prepare_gramsuite_load_path!(joinpath(REPO_ROOT, "data", "GRAMSuite.jl"); prepend=true)
    @eval import GRAMSuite
end
SpaceAGORA.EDGServices.require_provider()

function parse_arguments(args)
    opts = Dict("samples" => "1:16", "orbits" => "1", "mode" => "constellation", "workers" => "0",
                "smoke" => "", "n-aero" => "4", "n-vac" => "4", "companions" => "0", "links" => "off", "outdir" => joinpath(REPO_ROOT, "output", "mars_mixed_regime_constellation_campaign"),
                "no-warmup" => "false", "route" => "auto", "worker-threads" => "1", "plan" => "",
                "worker-start" => "early", "early-pool" => "off")
    for a in args
        m = match(r"^--([a-z-]+)(?:=(.*))?$", a)
        (m === nothing || !haskey(opts, m[1])) && error("Unknown argument $a")
        opts[m[1]] = m[2] === nothing ? "true" : m[2]
    end
    opts["mode"] in ("constellation", "separate") || error("--mode must be constellation or separate")
    opts["links"] in ("on", "off") || error("--links must be on or off")
    opts["links"] == "on" && opts["mode"] == "separate" && error("--links=on needs --mode=constellation")
    opts["route"] in ("auto", "threads") || error("--route must be auto or threads")
    (opts["route"] == "threads" || !isempty(opts["plan"])) && parse(Int, opts["workers"]) > 0 && error("--route=threads and --plan take no --workers")
    opts["worker-start"] in ("early", "campaign") || error("--worker-start must be early or campaign")
    opts["early-pool"] in ("on", "off") || error("--early-pool must be on or off")
    opts["worker-start"] == "campaign" && parse(Int, opts["workers"]) < 1 && error("--worker-start=campaign needs --workers>=1")
    opts["early-pool"] == "on" && parse(Int, opts["workers"]) > 0 && error("--early-pool=on is for --workers=0")
    return opts
end

stamp(msg) = (println("[", Libc.strftime("%H:%M:%S", time()), "] ", msg); flush(stdout))

# "1:16" or "3,5,8".
parse_samples(s) = occursin(':', s) ? (r = split(s, ':'); collect(parse(Int, r[1]):parse(Int, r[2]))) : parse.(Int, split(s, ','))

# Workers need the same files and kernels as the coordinator. The pool bootstraps
# SpaceAGORA, GRAMSuite and the default SPICE kernels; the study's own code and the
# EDG provider are loaded here.
function prepare_workers!(n::Int, threads_per_worker::Int=1)
    # Each worker loads SpaceAGORA, GRAMSuite and the EDG provider before it
    # reports back, which can exceed Distributed's 60 s default on a busy node.
    haskey(ENV, "JULIA_WORKER_TIMEOUT") || (ENV["JULIA_WORKER_TIMEOUT"] = "600")
    pool = SpaceAGORA.campaign_process_pool()
    ids = SpaceAGORA.ensure_process_workers!(pool, n; threads_per_worker)
    length(ids) == n || error("Started $(length(ids)) of $n process workers.")
    @sync for w in ids
        @async Distributed.remotecall_eval(Main, w, LOAD_STUDY)
    end
    return ids
end

const LOAD_STUDY = quote
    using SpaceAGORA, SpaceAGORAEDG, CSV, DataFrames, LinearAlgebra, Statistics
    SpaceAGORA.EDGServices.require_provider()
    include($(joinpath(@__DIR__, "campaign_sample.jl")))
    nothing
end

# The campaign router may grow the process pool past --workers. A grown worker
# lacks the study's code, so it cannot deserialize a sample (CampaignSolve is not
# defined there) and the campaign stalls (2026-12-18). The pool's warm-up hook runs
# on each worker it adds: load the study there, then run the warm-up sample. The
# closure holds only plain values, since CampaignSolve does not exist on the
# worker until LOAD_STUDY has run.
function grown_worker_setup(load_study::Expr, solve_args::Tuple, warm_job, warm::Bool)
    return () -> begin
        Core.eval(Main, load_study)
        warm && Base.invokelatest(() -> Main.CampaignSolve(solve_args...)(warm_job))
        nothing
    end
end

include(joinpath(@__DIR__, "campaign_sample.jl"))   # top level, so the solve's methods exist before main runs

function main(opts)
    samples = parse_samples(opts["samples"])
    mode = Symbol(opts["mode"])
    workers = parse(Int, opts["workers"])
    outdir = abspath(opts["outdir"])
    smoke = isempty(opts["smoke"]) ? nothing : parse(Float64, opts["smoke"])
    n_aero, n_vac = parse(Int, opts["n-aero"]), parse(Int, opts["n-vac"])
    companions, links = parse(Int, opts["companions"]), opts["links"] == "on"
    n_total = n_aero + n_vac + companions
    mkpath(outdir)

    # The workers inherit the coordinator's environment when they start.
    MarsMixedConstellation.set_gram_environment!()
    # The probe is the configuration a sample solves (one spacecraft in separate mode), so the features are derived, not declared.
    probe_args, _, info = MarsMixedConstellation.build_scenario(; n_aerobrakers=n_aero, n_vacuum=n_vac, companions=companions, n_orbits=parse(Float64, opts["orbits"]),
        links=links && mode === :constellation, spacecraft=mode === :constellation ? nothing : [1],
        mission_time_s=smoke, results_directory=joinpath(outdir, "probe"))
    jobs = mode === :constellation ? [(s, 0) for s in samples] : [(s, k) for s in samples for k in 1:n_total]
    features = SpaceAGORA.SimulationCampaigns.campaign_route_features(probe_args; samples=length(jobs),
        n_sats=mode === :constellation ? n_total : 1)
    stamp("route features: gram_lock_bound=$(features.gram_lock_bound) density_family=$(features.density_family) n_sats=$(features.n_sats) " *
          "mission_time_s=$(features.mission_time_s) has_control=$(features.has_control) n_links=$(features.n_links)")
    plan = !isempty(opts["plan"]) ? opts["plan"] : opts["route"] == "threads" ? "threads@w$(Threads.nthreads())" : nothing
    setup = grown_worker_setup(LOAD_STUDY, (n_aero, n_vac, companions, links, 1.0, 120.0, joinpath(outdir, "warmup")),
        (0, mode === :constellation ? 0 : 1), opts["no-warmup"] != "true")
    if opts["early-pool"] == "on"
        stamp("early pool start issued")
        planned = SpaceAGORA.start_campaign_pool(features; warmup=setup)
        stamp("early pool start returned: planned=$(planned)")
    end
    worker_start_early = opts["worker-start"] == "early"
    threads_per_worker = parse(Int, opts["worker-threads"])
    ids = workers >= 1 && worker_start_early ? prepare_workers!(workers, threads_per_worker) : Int[]
    solve = CampaignSolve(n_aero, n_vac, companions, links, parse(Float64, opts["orbits"]), smoke, outdir)

    # When the router picks the layout (no --workers, no --plan) the coordinator skips
    # its own warm-up, as a default script would: the router runs one coordinator
    # sample while its pool starts and none once the pool fills the cores, so the
    # warm-up only adds serial time before the call. On trx50 (128 samples,
    # 2026-12-19/20) it was 32 s of auto's 274 s, and auto without it took 243.7 and
    # 245.5 s against 237.3 and 244.6 s for --workers=64. With --early-pool=on the
    # warm-up also competed with the worker bootstraps (104 s to start beside it
    # against 76 s for --workers=64 under -t 1).
    router_layout = workers == 0 && plan === nothing
    if opts["no-warmup"] != "true" && !router_layout
        warm = CampaignSolve(n_aero, n_vac, companions, links, 1.0, 120.0, joinpath(outdir, "warmup"))
        warm_job = (0, mode === :constellation ? 0 : 1)
        @sync begin
            for w in ids
                @async Distributed.remotecall_wait(warm, w, warm_job)
            end
            @async warm(warm_job)
        end
    end

    # --plan pins the campaign route (a forced plan such as "threads@w64" or
    # "none@w1"): unpinned, the threads route and a serial run start a process pool
    # near the end of the campaign, which competes with the timed samples (trx50,
    # 2026-12-19).
    stamp("campaign call starts")
    t_call = time_ns()
    worker_start_early || (ids = prepare_workers!(workers, threads_per_worker))
    result = Base.ScopedValues.with(SpaceAGORA.PROCESS_WARMUP => setup) do
        run = () -> SpaceAGORA.run_monte_carlo(solve, jobs; route_features=features)
        plan === nothing ? run() : SpaceAGORA.ParallelProfiles.with_forced_plan(run; campaign=plan)
    end
    t_campaign_call_s = (time_ns() - t_call) / 1.0e9

    rows = DataFrame()
    for smp in result.samples
        job = smp.seed
        row = if smp.success
            v = smp.value
            (sample=v.sample, unit=v.unit == 0 ? "constellation" : "sc$(v.unit)", retcode=v.retcode,
             sim_time_s=v.sim_time_s, wall_s=v.wall_s,
             (Symbol("dE_sc$k") => v.dE[k] for k in 1:n_total)...,
             (Symbol("min_alt_m_sc$k") => v.min_alt_m[k] for k in 1:n_total)..., gc_s=v.gc_s, sample_gc_s=smp.gc_s, final_state_sha256=v.final_state_sha256,
             naccept=v.naccept, nf=v.nf, nreject=v.nreject)
        else
            (sample=job[1], unit=job[2] == 0 ? "constellation" : "sc$(job[2])", retcode="FAILED: " * first(sprint(showerror, smp.error), 200),
             sim_time_s=NaN, wall_s=NaN,
             (Symbol("dE_sc$k") => NaN for k in 1:n_total)...,
             (Symbol("min_alt_m_sc$k") => NaN for k in 1:n_total)..., gc_s=NaN, sample_gc_s=smp.gc_s, final_state_sha256="", naccept=-1, nf=-1, nreject=-1)
        end
        push!(rows, row; promote=true)
    end
    CSV.write(joinpath(outdir, "campaign_results.csv"), rows)
    # Final position and velocity per spacecraft of every successful solve, for
    # state-by-state comparison with a shared solve of the same constellation.
    finals = [hcat(DataFrame(sample=fill(smp.value.sample, nrow(smp.value.final_states)), unit=fill(smp.value.unit, nrow(smp.value.final_states))),
                   smp.value.final_states) for smp in result.samples if smp.success]
    isempty(finals) || CSV.write(joinpath(outdir, "final_states.csv"), reduce(vcat, finals))
    summary = @sprintf("mode=%s samples=%d solves=%d workers=%d pool_workers=%d coordinator_threads=%d route=%s runner_threads=%d local_slots=%d failed=%d campaign_wall_s=%.1f campaign_call_wall_s=%.1f",
        mode, length(samples), length(jobs), length(ids), length(SpaceAGORA.campaign_process_pool().workers), Threads.nthreads(), result.route, result.threads, result.local_slots,
        length(result.failed), result.elapsed_s, t_campaign_call_s)
    println(summary)
    write(joinpath(outdir, "campaign_summary.txt"), summary * "\n")
    # A campaign sized for process workers that ran in one process is not the
    # measurement asked for; fail so a batch job does not report it as one.
    (opts["route"] == "threads" || startswith(opts["plan"], "threads")) && result.route !== :threads && error("Asked for the threads route but the campaign ran on route $(result.route).")
    workers >= 1 && result.route !== :process && error("Asked for $workers process workers but the campaign ran on route $(result.route).")
    return nothing
end

# The router can start process workers on its own, including near the end of a
# campaign; remove them all, so none outlives the coordinator on a batch node.
try
    main(parse_arguments(ARGS))
finally
    SpaceAGORA.shutdown_process_pool!(SpaceAGORA.campaign_process_pool())
end
