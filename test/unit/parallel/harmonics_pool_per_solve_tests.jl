using Test
using SpaceAGORA
const SM_HPS = SpaceAGORA.SimulationModel
const PERT_HPS = SM_HPS.DynamicEffectors.PerturbationEffectors

# Regression: concurrent solves that shared one gravity model (isolate_state off)
# were handed the same scratch workspaces by a process-wide map keyed on the
# model, so workers of different solves wrote them at once. Forces were wrong and
# the concurrent flat run never finished. Each solve now owns its pools.
@testset "Harmonics batch pools are owned by the solve, not the model" begin
    gravity_file = normpath(joinpath(@__DIR__, "..", "..", "..", "data", "planets", "gravity", "EarthGGM05C.csv"))
    model = SM_HPS.GravitationalHarmonicsModel(8, 8, gravity_file, SM_HPS.Earth())
    before = PERT_HPS.harmonics_batch_pool_snapshot()
    ref_a = Ref{Any}(nothing)
    ref_b = Ref{Any}(nothing)
    pa = PERT_HPS._get_harmonics_batch_pool_cached!(ref_a, model, 4, 64)
    pb = PERT_HPS._get_harmonics_batch_pool_cached!(ref_b, model, 4, 64)
    # Same model, same shape: different solves must not share any workspace.
    @test pa !== pb
    @test !any(w -> any(v -> v === w, pb), pa)
    # A solve reuses its own pool, and the shared map is not touched.
    @test PERT_HPS._get_harmonics_batch_pool_cached!(ref_a, model, 4, 64) === pa
    @test PERT_HPS.harmonics_batch_pool_snapshot() === before
    # Bounded per solve.
    for b in (10, 40, 160, 640, 2560, 10240)
        PERT_HPS._get_harmonics_batch_pool_cached!(ref_a, model, 2, b)
    end
    @test length(ref_a[]) <= PERT_HPS.HARMONICS_BATCH_POOL_MAX_SHAPES
end

# A solve's one list of pools serves all of its harmonics models. The kernel
# indexes the workspace without bounds checks, so a pool built for a smaller
# field must never be handed to a larger one (it corrupted memory).
@testset "A solve's harmonics pool is never reused for a larger field" begin
    gravity_file = normpath(joinpath(@__DIR__, "..", "..", "..", "data", "planets", "gravity", "EarthGGM05C.csv"))
    small = SM_HPS.GravitationalHarmonicsModel(8, 8, gravity_file, SM_HPS.Earth())
    large = SM_HPS.GravitationalHarmonicsModel(20, 12, gravity_file, SM_HPS.Earth())
    ref = Ref{Any}(nothing)
    ps = PERT_HPS._get_harmonics_batch_pool_cached!(ref, small, 2, 16)
    pl = PERT_HPS._get_harmonics_batch_pool_cached!(ref, large, 2, 16)
    @test pl !== ps
    @test size(pl[1].A, 3) == large.L + 4
    @test size(pl[1].R, 2) == large.M + 3
    # Each model still finds its own pool again.
    @test PERT_HPS._get_harmonics_batch_pool_cached!(ref, small, 2, 16) === ps
    @test PERT_HPS._get_harmonics_batch_pool_cached!(ref, large, 2, 16) === pl
end
