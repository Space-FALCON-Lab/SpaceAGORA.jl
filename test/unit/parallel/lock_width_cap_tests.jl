using Test
using SpaceAGORA

const SEC = SpaceAGORA.SimulationEngine

@testset "native-lock width cap" begin
    @testset "the clamp only removes width, never adds it" begin
        params = (; shared_buffers = (; rhs_width_ceiling = Ref{Int}(3), solve_width = Ref(nothing)))
        wide = SEC._make_calib_flat_plan(12, :static)
        @test SEC._clamp_plan_to_lock_ceiling(wide, params).allotment == 3
        # Already under the ceiling: untouched, and the same object's other
        # fields survive.
        narrow = SEC._make_calib_flat_plan(2, :static)
        clamped = SEC._clamp_plan_to_lock_ceiling(narrow, params)
        @test clamped.allotment == 2
        @test clamped.scheduler === narrow.scheduler
        @test clamped.mode === narrow.mode
        # Unconstrained ceiling changes nothing.
        open_params = (; shared_buffers = (; rhs_width_ceiling = Ref{Int}(typemax(Int)), solve_width = Ref(nothing)))
        @test SEC._clamp_plan_to_lock_ceiling(wide, open_params).allotment == 12
        # No params, no clamp -- callers outside a solve are unaffected.
        @test SEC._clamp_plan_to_lock_ceiling(wide, nothing).allotment == 12
    end

    @testset "satellite_batch is exempt" begin
        # It takes its width from Polyester's own pool and honours neither
        # `allotment` nor the inner thread budget, so clamping the field would
        # change what the plan reports without changing what it runs.
        params = (; shared_buffers = (; rhs_width_ceiling = Ref{Int}(1), solve_width = Ref(nothing)))
        batch = SEC._make_calib_satellite_batch_plan()
        @test SEC._clamp_plan_to_lock_ceiling(batch, params) === batch
    end
end
