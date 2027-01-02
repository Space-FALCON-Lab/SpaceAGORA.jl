using Test
using SpaceAGORA

# Regression: a solve that switched its spin barrier on, or narrowed its thread count, put
# every Polyester worker of the process to sleep, including one that another solve had just
# launched. That solve's `@batch` then returned with the worker's slice never run, and with
# no error: in a campaign of 600 samples on 6 workers of 2 threads, 26 to 32 samples ended
# in a wrong state.
#
# The order of events is forced in a process of 2 threads, where Polyester has one worker,
# pinned to thread 2. A blocker holds thread 2 so the worker cannot start, one task runs an
# `@batch` and waits for its worker, and a second solve then does what puts idle workers to
# sleep. The blocker lets go only after the second solve has had time to touch the worker,
# so the old code fails here; too short a wait could only hide that failure, never cause one.
const PSO_SCRIPT = raw"""
using SpaceAGORA, Polyester
const SE = SpaceAGORA.SimulationEngine
const SM = SpaceAGORA.SimulationModel
const PP = SM.ParallelPolicy

function fill_batch!(out)
    @batch minbatch=1 for i in eachindex(out)
        out[i] = i
    end
    return out
end

function hold_thread(tid, holding, release)
    task = Task() do
        holding[] = true
        while !release[]
            GC.safepoint()
            ccall(:jl_cpu_pause, Cvoid, ())
        end
    end
    task.sticky = true
    ccall(:jl_set_task_tid, Cint, (Any, Cint), task, tid - 1)
    return schedule(task)
end

# The three places that put idle workers to sleep. Each returns whether it got there.

function start_on_carried_arm()
    key = (16, 2)
    SE._SPIN_BARRIER_CARRY[] = (; key, arm=true, schedule=nothing)
    tuner = SM.SpinBarrierTuner()
    p = (; shared_buffers=(; rhs_plan_step_cache=Ref{Any}(nothing)))
    SE._spin_barrier_start_solve!(p, tuner, true, key)
    return tuner.on
end

function width_hook(forced)
    sb = (; rhs_plan_step_cache=Ref{Any}(nothing), rhs_plan_override=Ref{Any}(nothing), solve_width=Ref{Any}(nothing),
          policy_env_config=Ref{Any}(nothing), spin_barrier_tuner=(; enabled=false, probing=false))
    p = (; shared_buffers=sb, is_active=[true])
    trial = PP.SolveWidthTrial(2; forced)
    return SE.SolveWidthHook(p, trial, 2, nothing, false, true, time_ns(), Base.gc_time_ns(), 0, time_ns(),
                             0.0, 1.0e4, false, 0, 0, nothing)
end
on_one_thread(hook) = hook.trial.arms[hook.trial.running].count == 1

function begin_on_fewer_threads()
    hook = width_hook([(1, 1), (1, 2)])
    SE._solve_width_begin!(hook)
    SE._solve_width_release!(hook)
    return on_one_thread(hook)
end

function change_to_fewer_threads()
    hook = width_hook([(1, 2), (1, 1)])
    SE._solve_width_begin!(hook)
    on_one_thread(hook) && return false
    for i in 1:1000
        hook((; stats=(; nf=7i), t=Float64(i)))
        on_one_thread(hook) && break
    end
    SE._solve_width_release!(hook)
    return on_one_thread(hook)
end

function overlap(sleeper)
    holding, release = Threads.Atomic{Bool}(false), Threads.Atomic{Bool}(false)
    blocker = hold_thread(2, holding, release)
    while !holding[]; yield(); end
    out = zeros(2)
    batch = Task(() -> fill_batch!(out)); batch.sticky = true; schedule(batch)
    # The batch keeps thread 1 until it waits for its worker; then this task goes on.
    while count(!iszero, out) == 0; yield(); end
    launched = count(!iszero, out) == 1                  # its worker's slice is still open
    timer = @async (sleep(0.2); release[] = true)        # starts once this task yields
    reached = sleeper()
    wait(batch); wait(blocker); wait(timer)
    after = fill_batch!(zeros(2))                        # the workers are usable again
    println(sleeper, " LAUNCHED=", launched, " REACHED=", reached, " OUT=", out, " AFTER=", after)
end

const SLEEPERS = (start_on_carried_arm, begin_on_fewer_threads, change_to_fewer_threads)
fill_batch!(zeros(2)); foreach(f -> f(), SLEEPERS)       # compiled before the timed part
foreach(overlap, SLEEPERS)
"""

@testset "a solve that puts idle Polyester workers to sleep leaves another solve's batch alone" begin
    script = tempname() * ".jl"
    write(script, PSO_SCRIPT)
    out = IOBuffer()
    cmd = `$(Base.julia_cmd()) --startup-file=no --threads=2,0 --project=$(Base.active_project()) $script`
    @test success(pipeline(cmd; stdout=out, stderr=stderr))
    lines = split(String(take!(out)), '\n')
    for sleeper in ("start_on_carried_arm", "begin_on_fewer_threads", "change_to_fewer_threads")
        @test "$sleeper LAUNCHED=true REACHED=true OUT=[1.0, 2.0] AFTER=[1.0, 2.0]" in lines
    end
end
