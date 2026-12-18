# One E6 point: one fresh process times `--solves` solves of one harness case under one
# harness mode, and writes one CSV row per solve with its wall time and a hash of the
# final state. The first `--warmup` solves are marked warm-up (they include compilation
# and the policy's calibration); every solve is still recorded.
#
#   julia --project=<env> -t <budget> e6_point.jl --case=gravity_4096sat_l50_vacuum_5800s \
#       --mode=predictive --solves=4 --warmup=1 --process=1 --out=<file.csv>
#
# The case and mode come from the parallelization_performance harness (cases.jl, modes.jl),
# so the physics are the harness's own. `--mode=policy` runs the shipped default: no harness
# mode, no forced plan and no policy environment variables, which is what a user gets.
# Any other name is a harness mode from modes.jl. E6_PROFILE picks the
# harness profile: full (default, the real mission length) or test (10 s arcs, dry runs).
const PPC = normpath(joinpath(@__DIR__, ".."))
# E6_SAVE_TRAJECTORY=1 keeps every step's state and dense output, as E6, E6h and E6g did.
# The default keeps only the endpoints, as a results-writing run does: the per-step
# trajectory was 92% of a 4096-spacecraft solve's allocation on the desktop (676 MB with it,
# 55 MB without) and all of its collections, and the final state is bit-identical either way.
const SAVE_TRAJECTORY = get(ENV, "E6_SAVE_TRAJECTORY", "0") == "1"
include(joinpath(PPC, "cli.jl")); include(joinpath(PPC, "modes.jl")); include(joinpath(PPC, "cases.jl"))

function e6_args(argv)
    a = Dict{String, String}()
    for s in argv
        k, v = split(s, "="; limit=2)
        a[lstrip(k, '-')] = v
    end
    return a
end

function e6_main(argv)
    a = e6_args(argv)
    case, modename, out = a["case"], a["mode"], a["out"]
    solves, warmup, proc = parse(Int, a["solves"]), parse(Int, a["warmup"]), parse(Int, get(a, "process", "1"))
    cfg = PPCConfig(profile=get(ENV, "E6_PROFILE", "full"))
    args = ppc_single_config(case, cfg)
    run1() = SimulationEngine.run_simulation(args; isolate_state=false, return_solution=true,
        save_trajectory=SAVE_TRAJECTORY)
    solve = if modename == "policy"
        run1
    else
        mode = ppc_mode_specs()[modename]
        env = ppc_mode_env_pairs(mode, cfg; outer_tasks=1)
        () -> ppc_with_envpairs(run1, mode, env; outer_tasks=1)
    end
    budget = SimulationModel.ParallelPolicy.effective_inner_thread_budget()
    new = !isfile(out)
    open(out, "a") do io
        new && println(io, "case,mode,threads,inner_budget,process,solve,warmup,wall_s,gc_s,naccept,final_state_hash,host,pid")
        for k in 1:solves
            GC.gc()
            t = @timed solve()
            sol = t.value
            h = string(hash(collect(sol.u[end])); base=16)
            println(io, join((case, modename, Threads.nthreads(), budget, proc, k, k <= warmup, t.time, t.gctime,
                              sol.stats.naccept, h, gethostname(), getpid()), ","))
            flush(io)
            println("E6 case=$case mode=$modename threads=$(Threads.nthreads()) budget=$budget process=$proc solve=$k ",
                    "warmup=$(k <= warmup) wall_s=$(t.time) hash=$h")
            flush(stdout)
        end
    end
end

e6_main(ARGS)
