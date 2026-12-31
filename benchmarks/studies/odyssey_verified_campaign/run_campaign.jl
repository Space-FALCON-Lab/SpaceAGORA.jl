# Dispersed Mars Odyssey MarsGRAM aerobraking campaign: N perturbed members of the
# verified Sec. V.C configuration (odyssey_marsgram.toml), each with the per-pass
# perturbed MarsGRAM density (look-ahead design, per-pass reseed, density scale
# 1.0, winds nominal) and its own seed, run through run_monte_carlo; or the
# nominal member alone (perturbation off, seed 1001: the verified configuration).
#
#   julia --project=. -t 1 benchmarks/studies/odyssey_verified_campaign/run_campaign.jl \
#       [--seeds=101:228] [--orbits=42] [--member=campaign|nominal] [--plan=process@w64] \
#       [--workers=N] [--outdir=DIR] [--no-warmup] [--keep-history]
#
# --orbits=N+2 runs to the apoapsis after pass N+1, which gives the N+1 apoapses and
# N passes an N-pass analysis needs (analyze_campaign.py; N = 40 by default).
# --plan pins the campaign route (a forced plan such as "process@w64" or "none@w1"),
# inside ParallelProfiles.with_forced_plan; unpinned, the planner chooses. --workers=W
# starts W single-thread process workers before the campaign and warms them and the
# coordinator concurrently with a 2-orbit member (one drag pass, so the pass-mode path
# compiles), outside the timed campaign; --no-warmup skips the warm-up. With --plan
# naming the process route, --workers must be at least the plan's width.
# --keep-history keeps the nominal member's full state history (simulation_results.csv)
# for the equivalence check; it also restores the telemetry runner's solver-step storage.
# The per-step solver history is otherwise off (SPACEAGORA_SOLVER_SAVE_EVERYSTEP/SAVE_ON
# = false) unless set in the environment.
#
# Writes OUTDIR/samples.csv (one row per member, with each member's own solve time and
# the dispatcher's per-sample elapsed time), OUTDIR/campaign.toml (route, workers, wall
# time, member totals, environment snapshot), and per-member per_orbit.csv and
# per_pass_r.csv under OUTDIR/sample_seed<seed>/. Each member's outcome is classified
# (member_status.jl).
using SpaceAGORA
using DataFrames, CSV, TOML, Dates, Printf
using Distributed: Distributed

const REPO_ROOT = normpath(joinpath(@__DIR__, "..", "..", ".."))

# GRAMSuite must be imported at top level before the scenario is built.
if !isdefined(SpaceAGORA, :GRAMSuite)
    SpaceAGORA.RuntimeServices._prepare_gramsuite_load_path!(joinpath(REPO_ROOT, "data", "GRAMSuite.jl"); prepend=true)
    @eval import GRAMSuite
end

function parse_arguments(args)
    opts = Dict("seeds" => "101:228", "orbits" => "42", "member" => "campaign", "plan" => "", "workers" => "0",
                "outdir" => joinpath(REPO_ROOT, "output", "odyssey_verified_campaign"),
                "no-warmup" => "false", "keep-history" => "false")
    for a in args
        m = match(r"^--([a-z-]+)(?:=(.*))?$", a)
        (m === nothing || !haskey(opts, m[1])) && error("Unknown argument $a")
        opts[m[1]] = m[2] === nothing ? "true" : m[2]
    end
    opts["member"] in ("campaign", "nominal") || error("--member must be campaign or nominal")
    return opts
end

const OPTS = parse_arguments(ARGS)
const OUT = abspath(OPTS["outdir"])
const ORBITS = parse(Int, OPTS["orbits"])
const MEMBER = OPTS["member"]
const SEEDS = let r = split(OPTS["seeds"], ":")
    collect(parse(Int, r[1]):parse(Int, r[end]))
end
# The analysis horizon these orbit events reach: N passes for --orbits=N+2.
const HORIZON_PASSES = ORBITS - 2
HORIZON_PASSES >= 1 || error("--orbits=$ORBITS reaches no complete pass; use N+2 for an N-pass horizon")
include(joinpath(@__DIR__, "member_status.jl"))
using .DispersedMemberStatus
mkpath(OUT)

# Run-wide environment, set before anything spawns so pool workers inherit it: the
# runner's solver and GRAM settings (as TelemetryVerification's runner applies them
# per solve) plus the perturbation mode. No per-member ENV change happens anywhere,
# which is what makes the members safe on any route.
# SPACEAGORA_GRAM_PROCESS_POOL=off: the GRAM process service on this tree skips the
# above-EI polyfit rule and moves Mars trajectories by 90 to 172 m.
# SPACEAGORA_GRAM_WIND_MODE=nominal is explicit: the pinned GRAMSuite defaults to it,
# an older checkout defaults to perturbed winds.
const PERTURBED = MEMBER != "nominal"
for (k, v) in [
    "SPACEAGORA_WARN_NORMALIZE" => "0",
    "SPACEAGORA_WARN_DEPRECATED_CONFIG" => "0",
    "SPACEAGORA_GRAM_OFFLINE_SURROGATE" => "off",
    "SPACEAGORA_GRAM_STATIC_GRID" => "off",
    "SPACEAGORA_GRAM_TRACK_CACHE" => "off",
    "SPACEAGORA_GRAM_GLOBAL_LOCK" => "on",
    "SPACEAGORA_GRAM_PROCESS_POOL" => "off",
    "SPACEAGORA_GRAM_WIND_MODE" => "nominal",
    "SPACEAGORA_GRAM_DENSITY_PERTURBATION" => PERTURBED ? "pass" : "off",
    "SPACEAGORA_GRAM_DENSITY_PERTURBATION_PASS_RESEED" => "1",
    "SPACEAGORA_GRAM_DENSITY_PERTURBATION_PASS_DT_S" => "1.0",
    "SPACEAGORA_GRAM_DENSITY_PERTURBATION_LOG" => "results_directory",
    "SPACEAGORA_CAMPAIGN_DISPATCH_TRACE" => "1",
    "JULIA_WORKER_TIMEOUT" => get(ENV, "JULIA_WORKER_TIMEOUT", "600"),
]
    ENV[k] = v
end

using SpaceAGORA.TelemetryVerification
const TV = SpaceAGORA.TelemetryVerification
const SC = SpaceAGORA.SimulationCampaigns
const SAMPLE_FILE = joinpath(@__DIR__, "odyssey_sample.jl")

const SOLVER_MODE = TV._telemetry_solver_mode()
ENV["SPACEAGORA_SOLVER_MODE"] = SOLVER_MODE
ENV["SPACEAGORA_SOLVER_MAXITERS"] = string(TV._telemetry_solver_maxiters(:full))
# The campaign never reads the per-step solver record (only the telemetry runner's
# fallback_used flag does), so the history stays off unless set in ENV or kept with
# --keep-history; it cuts the per-sample solve time 16-24% with identical outputs.
for name in ("SPACEAGORA_SOLVER_SAVE_EVERYSTEP", "SPACEAGORA_SOLVER_SAVE_ON")
    ENV[name] = OPTS["keep-history"] == "true" ? TV._telemetry_solver_save_env(name, SOLVER_MODE) :
                isempty(strip(get(ENV, name, ""))) ? "false" : strip(ENV[name])
end

TV._planet_from_name("mars")                      # furnish kernels on the coordinator
Base.include(Main, SAMPLE_FILE)

# Per-pass seeds must not collide across members.
let s = [SpaceAGORA.SimulationModel.SimulationCallbacks._gram_pass_seed(m, k) for m in SEEDS for k in 1:ORBITS]
    length(unique(s)) == length(s) || error("per-pass GRAM seeds collide across members")
end

member_dir(seed) = PERTURBED ? joinpath(OUT, "sample_seed$(seed)") : joinpath(OUT, "nominal")

const ENV_SNAPSHOT = Dict(k => v for (k, v) in ENV if startswith(k, "SPACEAGORA_") || k in ("JULIA_NUM_THREADS", "JULIA_WORKER_TIMEOUT"))

# What a process worker runs once, before its first member: furnish the Mars kernels
# and load the sample module (workers bootstrap only SpaceAGORA and GRAMSuite).
const LOAD_SAMPLE = quote
    SpaceAGORA.TelemetryVerification._planet_from_name("mars")
    isdefined(Main, :OdysseyDispersedSample) || Base.include(Main, $SAMPLE_FILE)
    nothing
end

if MEMBER == "nominal"
    # The same untimed 2-orbit warm-up as the campaign's, so the member's solve time
    # excludes first-call compilation.
    if OPTS["no-warmup"] != "true"
        warm_s = @elapsed Base.invokelatest(Main.OdysseyDispersedSample.run_member, 1001, false, 2, joinpath(OUT, "_warmup"))
        @printf("prewarm warm=%.1f s\n", warm_s)
        flush(stdout)
    end
    r = Base.invokelatest(Main.OdysseyDispersedSample.run_member, 1001, false, ORBITS, member_dir(1001);
                          keep_history=OPTS["keep-history"] == "true")
    r = merge(r, (status=member_status(merge(r, (dispatch_success=true,)); horizon_passes=HORIZON_PASSES),))
    CSV.write(joinpath(OUT, "nominal_summary.csv"), DataFrame([r]))
    println(r)
else
    workers = parse(Int, OPTS["workers"])
    warm_enabled = OPTS["no-warmup"] != "true"
    warm_seed = minimum(SEEDS) - 1
    # The warm member is 2 orbits with a seed outside SEEDS, into a scratch directory.
    warm = let out = joinpath(OUT, "_warmup"), s = warm_seed, load = LOAD_SAMPLE
        () -> begin
            isdefined(Main, :OdysseyDispersedSample) || Core.eval(Main, load)
            Base.invokelatest(Main.OdysseyDispersedSample.run_member, s, true, 2, joinpath(out, "pid$(getpid())"))
            nothing
        end
    end
    sample = let orbits = ORBITS, out = OUT, load = LOAD_SAMPLE
        seed -> begin
            isdefined(Main, :OdysseyDispersedSample) || Core.eval(Main, load)
            Base.invokelatest(Main.OdysseyDispersedSample.run_member, seed, true, orbits,
                              joinpath(out, "sample_seed$(seed)"))
        end
    end
    probe_args = TV._with_study_settings(
        TV._make_orbit_args(Main.OdysseyDispersedSample.member_cfg(SEEDS[1], true), ORBITS); quick=false)
    features = SC.campaign_route_features(probe_args; samples=length(SEEDS))

    # Provision and warm the pool before the campaign, concurrently, so neither
    # worker start-up nor first-call compilation is in the timed campaign. Without
    # it the pool warms each new worker by running the real first sample, one worker
    # after another.
    pool = SpaceAGORA.campaign_process_pool()
    pool_ids = Int[]
    provision_s = 0.0
    if workers >= 1
        provision_s = @elapsed (pool_ids = SpaceAGORA.ensure_process_workers!(pool, workers))
        length(pool_ids) == workers || error("Started $(length(pool_ids)) of $workers process workers.")
    end
    warm_s = 0.0
    if warm_enabled
        warm_s = @elapsed begin
            @sync begin
                Threads.@spawn warm()                             # the coordinator, for serial and local slots
                for w in pool_ids
                    @async Distributed.remotecall_wait(warm, w)
                end
            end
        end
    end
    @printf("prewarm pool=%d provision=%.1f s warm=%.1f s\n", length(pool_ids), provision_s, warm_s)
    flush(stdout)

    # Pool growth by the router (an unpinned campaign without --workers) warms the new
    # workers with the same 2-orbit member.
    setup = let load = LOAD_SAMPLE, warm = warm, enabled = warm_enabled
        () -> (Core.eval(Main, load); enabled && warm(); nothing)
    end
    started = now(UTC)
    campaign() = Base.ScopedValues.with(SpaceAGORA.PROCESS_WARMUP => setup) do
        SpaceAGORA.run_monte_carlo(sample, SEEDS; route_features=features)
    end
    result = try
        isempty(OPTS["plan"]) ? campaign() :
            SpaceAGORA.ParallelProfiles.with_forced_plan(campaign; campaign=OPTS["plan"])
    finally
        SpaceAGORA.shutdown_process_pool!(pool)
    end
    finished = now(UTC)

    rows = map(result.samples) do s
        v = s.success ? s.value : nothing
        base = (index=s.index, seed=s.seed, dispatch_success=s.success, dispatch_elapsed_s=s.elapsed_s,
                error=s.success ? "" : sprint(showerror, s.error))
        v === nothing ? base : merge(base, v)
    end
    df = vcat([DataFrame([r]) for r in rows]...; cols=:union)
    df.status = [member_status(r; horizon_passes=HORIZON_PASSES) for r in rows]
    CSV.write(joinpath(OUT, "samples.csv"), df)
    counts = status_counts(rows; horizon_passes=HORIZON_PASSES)
    execution = member_execution_totals(rows)
    summary = Dict{String, Any}(
        "route" => string(result.route), "plan" => OPTS["plan"], "consumers" => result.threads,
        "local_slots" => result.local_slots, "workers" => workers,
        "wall_s" => result.elapsed_s, "started_utc" => string(started), "finished_utc" => string(finished),
        "n_samples" => length(result.samples), "horizon_passes" => HORIZON_PASSES,
        "n_complete" => counts["complete"], "n_early_terminated" => counts["early_termination"],
        "n_solver_failed" => counts["solver_failure"], "n_dispatch_failed" => counts["dispatch_failure"],
        "sum_member_solve_s" => execution.sum_member_solve_s,
        "sum_dispatch_elapsed_s" => sum(df.dispatch_elapsed_s),
        "distinct_member_pids" => execution.distinct_member_pids,
        "coordinator_pid" => getpid(), "julia_threads" => Threads.nthreads(),
        "seeds" => SEEDS, "orbits_requested" => ORBITS,
        "prewarm_pool_workers" => length(pool_ids), "prewarm_provision_s" => provision_s,
        "prewarm_warm_s" => warm_s, "prewarm_seed" => warm_seed, "prewarm_orbits" => 2,
        "commit" => get(() -> strip(read(`git -C $REPO_ROOT rev-parse HEAD`, String)), ENV, "SPACEAGORA_RUN_COMMIT"),
        "host" => gethostname(), "env" => ENV_SNAPSHOT)
    open(io -> TOML.print(io, summary), joinpath(OUT, "campaign.toml"), "w")
    @printf("campaign route=%s plan=%s consumers=%d local_slots=%d wall=%.1f s complete=%d early_terminated=%d solver_failed=%d dispatch_failed=%d sum_solve=%.1f s pids=%d\n",
            summary["route"], OPTS["plan"], result.threads, result.local_slots, result.elapsed_s,
            counts["complete"], counts["early_termination"], counts["solver_failure"], counts["dispatch_failure"],
            summary["sum_member_solve_s"], summary["distinct_member_pids"])
end
