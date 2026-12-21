# Sec. V aerobraking reconstructions (Mars Odyssey Tolson and MarsGRAM, Venus Express ORVM) through
# SpaceAGORA's exported telemetry verification entry point.
#
#   julia --startup-file=no --project=. benchmarks/studies/sec5_reconstructions/run_reconstructions.jl \
#       --runs=odyssey_tolson,odyssey_marsgram,vex_orvm_g115,vex_orvm_f --profile=full --outdir=<dir>
#
# Writes <outdir>/<run>/telemetry_orbit_accuracy_{summary,errors}.csv and <outdir>/<run>/run_meta.toml.
# VEX runs also write states.csv (SPACEAGORA_TELEMETRY_STATE_OUT) for post/analyze_orvm.py.
using SpaceAGORA
using SpaceAGORA.TelemetryVerification
using TOML

const TREE = pkgdir(SpaceAGORA)
const HERE = @__DIR__
const ALL_RUNS = ["odyssey_tolson", "odyssey_marsgram", "vex_orvm_g115", "vex_orvm_f", "vex_orvm_gfit", "vex_orvm_vg", "vex_V5pd", "vex_orvm_fgrid", "odyssey_tolson_passkeyed_anchored", "odyssey_marsgram_anchored", "vex_V5pd_pubel"]
const DEFAULT_RUNS = ["odyssey_tolson", "odyssey_marsgram", "vex_orvm_g115", "vex_orvm_f"]

function parse_args(args)
    opts = Dict("runs" => join(DEFAULT_RUNS, ","), "profile" => "full", "outdir" => "")
    for a in args
        m = match(r"^--(runs|profile|outdir)=(.+)$", a)
        m === nothing && error("unknown argument '$a'; use --runs=a,b --profile=full|quick --outdir=<dir>")
        opts[m[1]] = m[2]
    end
    isempty(opts["outdir"]) && error("--outdir is required")
    opts["profile"] in ("full", "quick") || error("--profile must be full or quick")
    runs = String.(split(opts["runs"], ","))
    bad = setdiff(runs, ALL_RUNS)
    isempty(bad) || error("unknown runs $(bad); known: $(join(ALL_RUNS, ", "))")
    return runs, Symbol(opts["profile"]), abspath(opts["outdir"])
end

# Env first, so git is not called when the launcher already recorded the commit.
run_commit() = get(() -> readchomp(`git -C $TREE rev-parse HEAD`), ENV, "SPACEAGORA_RUN_COMMIT")

function load_gram_if_needed(manifest)
    # gram_pass_exponential builds a GRAM atmosphere too (VEX measured-drag run).
    occursin(r"atmosphere_model\s*=\s*\"(GRAM|gram_pass_exponential)\"", read(manifest, String)) || return
    isdefined(SpaceAGORA, :GRAMSuite) && return
    # Same loading route as benchmarks/studies/odyssey_verified_campaign: data/GRAMSuite.jl is a checkout or symlink of GRAMSuite.jl.
    SpaceAGORA.RuntimeServices._prepare_gramsuite_load_path!(joinpath(TREE, "data", "GRAMSuite.jl"); prepend=true)
    @eval import GRAMSuite
end

function run_one(name, profile, outdir)
    manifest = joinpath(HERE, "manifests", name * ".toml")
    dir = joinpath(outdir, name); mkpath(dir)
    # Set per run: a value left over from a VEX run would make later runs overwrite its states.
    delete!(ENV, "SPACEAGORA_TELEMETRY_STATE_OUT")
    startswith(name, "vex_") && (ENV["SPACEAGORA_TELEMETRY_STATE_OUT"] = joinpath(dir, "states.csv"))
    elapsed = @elapsed result = run_verification(VerificationRequest(; profile,
        out_summary=joinpath(dir, "telemetry_orbit_accuracy_summary.csv"),
        out_errors=joinpath(dir, "telemetry_orbit_accuracy_errors.csv"),
        manifest_path=manifest, enforce=false, generate_plots=false))
    # The scenario's rel/abs tolerances are not part of VerificationResult; only dt_max_orbit_s is a summary column.
    # The env values below (and the scale) are what a rerun needs to reproduce them.
    row = first(eachrow(result.summary))
    meta = Dict{String,Any}(
        "run" => name, "profile" => String(profile), "commit" => run_commit(), "host" => gethostname(),
        "julia" => string(VERSION), "threads" => Threads.nthreads(),
        "manifest" => relpath(manifest, TREE), "elapsed_s" => elapsed,
        "tolerance_scale" => parse(Float64, get(ENV, "SPACEAGORA_TELEMETRY_TOLERANCE_SCALE", "1.0")),
        "env" => Dict(k => v for (k, v) in ENV if startswith(k, "SPACEAGORA_TELEMETRY_") || k == "SPACEAGORA_GRAM_WIND_MODE"),
        "effective" => Dict{String,Any}(
            "dt_max_orbit_s" => hasproperty(row, :dt_max_orbit_s) ? row.dt_max_orbit_s : "not exposed",
            "rel_orbit" => "not exposed", "abs_orbit" => "not exposed", "rel_atm" => "not exposed",
            "abs_atm" => "not exposed", "dt_max_atm_s" => "not exposed"))
    open(io -> TOML.print(io, meta), joinpath(dir, "run_meta.toml"), "w")
    println(result.summary)
    return elapsed
end

function main(args)
    runs, profile, outdir = parse_args(args)
    get!(ENV, "SPACEAGORA_GRAM_WIND_MODE", "nominal")
    mkpath(outdir)
    cd(TREE)
    for name in runs
        println("== ", name, " (", profile, ")")
        # The GRAM extension is defined by this import, so run_one must start in a newer world age.
        load_gram_if_needed(joinpath(HERE, "manifests", name * ".toml"))
        println("   elapsed ", round(Base.invokelatest(run_one, name, profile, outdir); digits=1), " s")
    end
end

main(ARGS)
