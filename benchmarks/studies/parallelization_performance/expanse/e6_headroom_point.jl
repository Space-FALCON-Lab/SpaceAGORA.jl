# One E6 headroom point: e6_point.jl's per-solve record (wall time, GC, final-state hash)
# plus the change in this process's context switches over the solve, summed over all of
# its threads from /proc/self/task/*/status (Linux only). Involuntary switches count how
# often the OS took a core away from one of this process's threads.
#
#   julia --project=<env> -t 128 e6_headroom_point.jl --case=... --solves=4 --warmup=1 \
#       --arm=inner120 --out=<file.csv>
#
# The inner width is set from outside (SPACEAGORA_INNER_THREAD_BUDGET); the CSV records
# the width the policy resolved. E6_GC_OFF=1 disables the garbage collector for each
# solve and collects between solves, so a solve's wall time holds no collection. Always the shipped default policy, as E6's "policy" mode.
const PPC = normpath(joinpath(@__DIR__, ".."))
# E6_SAVE_TRAJECTORY=1 keeps every step's state and dense output, as E6, E6h and E6g did.
# The default keeps only the endpoints, as a results-writing run does: the per-step
# trajectory was 92% of a 4096-spacecraft solve's allocation on the desktop (676 MB with it,
# 55 MB without) and all of its collections, and the final state is bit-identical either way.
const SAVE_TRAJECTORY = get(ENV, "E6_SAVE_TRAJECTORY", "0") == "1"
include(joinpath(PPC, "cli.jl")); include(joinpath(PPC, "modes.jl")); include(joinpath(PPC, "cases.jl"))

function context_switches()
    vol = invol = 0
    for task in readdir("/proc/self/task")
        for line in eachline("/proc/self/task/$task/status")
            startswith(line, "voluntary_ctxt_switches:") && (vol += parse(Int, split(line)[2]))
            startswith(line, "nonvoluntary_ctxt_switches:") && (invol += parse(Int, split(line)[2]))
        end
    end
    return vol, invol
end

function headroom_main(argv)
    a = Dict(lstrip(k, '-') => v for (k, v) in (split(s, "="; limit=2) for s in argv))
    case, arm, out = String(a["case"]), String(a["arm"]), String(a["out"])
    solves, warmup = parse(Int, a["solves"]), parse(Int, a["warmup"])
    args = ppc_single_config(case, PPCConfig(profile=get(ENV, "E6_PROFILE", "full")))
    budget = SimulationModel.ParallelPolicy.effective_inner_thread_budget()
    new = !isfile(out)
    open(out, "a") do io
        new && println(io, "case,arm,threads,inner_budget,solve,warmup,wall_s,gc_s,naccept,vol_ctxsw,invol_ctxsw,os_threads,final_state_hash,host,pid")
        for k in 1:solves
            GC.gc()
            gc_off = get(ENV, "E6_GC_OFF", "0") == "1"
            v0, i0 = context_switches()
            gc_off && GC.enable(false)
            t = @timed SimulationEngine.run_simulation(args; isolate_state=false, return_solution=true,
        save_trajectory=SAVE_TRAJECTORY)
            gc_off && GC.enable(true)
            v1, i1 = context_switches()
            sol = t.value
            h = string(hash(collect(sol.u[end])); base=16)
            println(io, join((case, arm, Threads.nthreads(), budget, k, k <= warmup, t.time, t.gctime, sol.stats.naccept,
                              v1 - v0, i1 - i0, length(readdir("/proc/self/task")), h, gethostname(), getpid()), ","))
            flush(io)
            println("E6H arm=$arm threads=$(Threads.nthreads()) budget=$budget solve=$k warmup=$(k <= warmup) ",
                    "wall_s=$(t.time) invol_ctxsw=$(i1 - i0) hash=$h")
            flush(stdout)
        end
    end
end

headroom_main(ARGS)
