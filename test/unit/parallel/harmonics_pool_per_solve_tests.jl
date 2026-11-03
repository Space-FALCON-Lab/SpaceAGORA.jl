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
