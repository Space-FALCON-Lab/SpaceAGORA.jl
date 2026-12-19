# Is the campaign's nominal member the verified Sec. V.C configuration? Two paths run the
# same manifest truncated to N orbits, each in its own process (a second GRAM model in one
# process hits a world-age problem), and their saved histories are compared:
#
#   julia --project=. equivalence_check.jl --path=runner --orbits=3 --out=DIR   # the telemetry runner's own path
#   julia --project=. equivalence_check.jl --path=member --orbits=3 --out=DIR   # the campaign's nominal member
#   julia --project=. equivalence_check.jl --compare=DIR/runner.csv,DIR/member.csv
#
# The runner path runs under the runner's own environment (it sets the solver and GRAM
# settings per solve itself); the member path runs under run_campaign.jl's run-wide
# environment, set here from the same list. --gram-process-pool=off|default and
# --wind-mode=nominal|default apply to both, so the effect of each can be isolated.
using SpaceAGORA, DataFrames, CSV, Printf

function parse_arguments(args)
    opts = Dict("path" => "", "orbits" => "3", "out" => "", "compare" => "", "gram-process-pool" => "default",
                "wind-mode" => "default")
    for a in args
        m = match(r"^--([a-z-]+)=(.*)$", a)
        (m === nothing || !haskey(opts, m[1])) && error("Unknown argument $a")
        opts[m[1]] = m[2]
    end
    return opts
end
const OPTS = parse_arguments(ARGS)

function compare_histories(a_path, b_path)
    a, b = CSV.read(a_path, DataFrame), CSV.read(b_path, DataFrame)
    @printf("A %s: %d rows x %d columns\nB %s: %d rows x %d columns\n", a_path, nrow(a), ncol(a), b_path, nrow(b), ncol(b))
    common = intersect(names(a), names(b))
    println("only in A: ", setdiff(names(a), common), "\nonly in B: ", setdiff(names(b), common))
    nrow(a) == nrow(b) || (println("ROW COUNTS DIFFER; comparing the common prefix"); n = min(nrow(a), nrow(b)); a = a[1:n, :]; b = b[1:n, :])
    all_identical = true
    for c in common
        x, y = a[!, c], b[!, c]
        eltype(x) <: Real && eltype(y) <: Real || continue
        d = maximum(abs.(Float64.(x) .- Float64.(y)))
        same = all(isequal.(x, y))
        all_identical &= same
        @printf("%-22s max|A-B| = %.6e  bit-identical = %s\n", c, d, same)
    end
    println(all_identical && nrow(a) == nrow(b) ? "RESULT: histories bit-identical over the common columns" : "RESULT: histories DIFFER")
end

if !isempty(OPTS["compare"])
    compare_histories(split(OPTS["compare"], ',')...)
    exit(0)
end

const REPO_ROOT = normpath(joinpath(@__DIR__, "..", "..", ".."))
SpaceAGORA.RuntimeServices._prepare_gramsuite_load_path!(joinpath(REPO_ROOT, "data", "GRAMSuite.jl"); prepend=true)
@eval import GRAMSuite
OPTS["gram-process-pool"] == "off" && (ENV["SPACEAGORA_GRAM_PROCESS_POOL"] = "off")
OPTS["wind-mode"] == "nominal" && (ENV["SPACEAGORA_GRAM_WIND_MODE"] = "nominal")
const TV = SpaceAGORA.TelemetryVerification
const ORBITS = parse(Int, OPTS["orbits"])
const OUT = abspath(OPTS["out"]); mkpath(OUT)
TV._planet_from_name("mars")
include(joinpath(@__DIR__, "odyssey_sample.jl"))

if OPTS["path"] == "runner"
    cfg = OdysseyDispersedSample.member_cfg(1001, false)   # the manifest unchanged: seed 1001, scales 0
    args = TV._with_study_settings(TV._make_orbit_args(cfg, ORBITS); quick=false)
    run = TV._run_simulation_dataframe(args, cfg.name, cfg.atmosphere_truth, :full;
                                       extra_callbacks=TV._scenario_extra_callbacks(cfg))
    CSV.write(joinpath(OUT, "runner.csv"), run.results_df)
    @printf("runner path: rows=%d solve=%.1f s retcode=%s\n", nrow(run.results_df), run.elapsed_s, run.solver_info.solver_retcode)
elseif OPTS["path"] == "member"
    # The campaign's run-wide environment (run_campaign.jl), nominal member.
    for (k, v) in ["SPACEAGORA_WARN_NORMALIZE" => "0", "SPACEAGORA_WARN_DEPRECATED_CONFIG" => "0",
                   "SPACEAGORA_GRAM_OFFLINE_SURROGATE" => "off", "SPACEAGORA_GRAM_STATIC_GRID" => "off",
                   "SPACEAGORA_GRAM_TRACK_CACHE" => "off", "SPACEAGORA_GRAM_GLOBAL_LOCK" => "on",
                   "SPACEAGORA_GRAM_DENSITY_PERTURBATION" => "off",
                   "SPACEAGORA_GRAM_DENSITY_PERTURBATION_PASS_RESEED" => "1",
                   "SPACEAGORA_GRAM_DENSITY_PERTURBATION_PASS_DT_S" => "1.0",
                   "SPACEAGORA_GRAM_DENSITY_PERTURBATION_LOG" => "results_directory"]
        ENV[k] = v
    end
    mode = TV._telemetry_solver_mode()
    ENV["SPACEAGORA_SOLVER_MODE"] = mode
    ENV["SPACEAGORA_SOLVER_MAXITERS"] = string(TV._telemetry_solver_maxiters(:full))
    ENV["SPACEAGORA_SOLVER_SAVE_EVERYSTEP"] = TV._telemetry_solver_save_env("SPACEAGORA_SOLVER_SAVE_EVERYSTEP", mode)
    ENV["SPACEAGORA_SOLVER_SAVE_ON"] = TV._telemetry_solver_save_env("SPACEAGORA_SOLVER_SAVE_ON", mode)
    r = OdysseyDispersedSample.run_member(1001, false, ORBITS, joinpath(OUT, "member"); keep_history=true)
    cp(joinpath(OUT, "member", "simulation_results.csv"), joinpath(OUT, "member.csv"); force=true)
    @printf("member path: solve=%.1f s retcode=%s\n", r.solve_s, r.retcode)
else
    error("--path must be runner or member")
end
