# Runs thread_scaling.jl with one right-hand-side plan forced, as the
# parallelization_performance harness's rhs_* modes do (rhs_mode forced, plan sweep off).
# The forced plan reaches the tasks the solve spawns. The engine's plan telemetry
# (rhs_plan_mode) records only plans chosen from the calibration cache or a sweep, so it
# reads "none" for a forced plan; the check below reads the mode the engine resolves
# instead, the value run_simulation snapshots into its RHS configuration.
#
#   julia --project=<env> -t <threads> forced_rhs.jl --rhs-mode=<mode> <thread_scaling.jl options>
#
# <mode> is serial, satellite_batch, per_satellite_effector_reduce or
# flat_constellation_effector_queue.
using SpaceAGORA

option(name) = findfirst(startswith("--$name="), ARGS)
value(i) = split(ARGS[i], "="; limit=2)[2]
i = option("rhs-mode")
i === nothing && error("--rhs-mode is required")
mode = value(i)
deleteat!(ARGS, i)

SpaceAGORA.ParallelProfiles.with_forced_plan(rhs_mode=Symbol(mode), trial=false) do
    resolved = SpaceAGORA.SimulationEngine._rhs_execution_mode_env()
    resolved === Symbol(mode) || error("forced rhs_mode=$mode but the engine resolves $resolved")
    println("forced rhs_mode=$mode; the engine resolves $resolved")
    include(joinpath(@__DIR__, "thread_scaling.jl"))
end
