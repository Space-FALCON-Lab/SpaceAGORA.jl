using Test
using SpaceAGORA

const SEC = SpaceAGORA.SimulationEngine

@testset "solve-budget clamp" begin
    env(budget) = Ref{Any}(SpaceAGORA.SimulationModel.PolicyDecisionEnvConfig(budget, false, true, true))
    narrowed(budget) = (; shared_buffers = (; policy_env_config = env(budget), solve_width = Ref{Any}(4)))

    @testset "the clamp only removes width, never adds it" begin
        wide = SEC._make_calib_flat_plan(12, :static)
        @test SEC._clamp_plan_to_solve_budget(wide, narrowed(3)).allotment == 3
        narrow = SEC._make_calib_flat_plan(2, :static)
        clamped = SEC._clamp_plan_to_solve_budget(narrow, narrowed(3))
        @test clamped.allotment == 2
        @test clamped.scheduler === narrow.scheduler
        @test clamped.mode === narrow.mode
        # No trial narrowing the budget, or no params: untouched.
        idle = (; shared_buffers = (; policy_env_config = env(3), solve_width = Ref{Any}(nothing)))
        @test SEC._clamp_plan_to_solve_budget(wide, idle).allotment == 12
        @test SEC._clamp_plan_to_solve_budget(wide, nothing).allotment == 12
    end

    @testset "satellite_batch is exempt" begin
        batch = SEC._make_calib_satellite_batch_plan()
        @test SEC._clamp_plan_to_solve_budget(batch, narrowed(1)) === batch
    end
end
