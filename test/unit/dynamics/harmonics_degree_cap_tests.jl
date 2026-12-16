# The opt-in degree cap sums only the degrees whose estimated tail exceeds the
# tolerance at the spacecraft's radius. It must bound the dropped acceleration,
# leave the default (no cap) bit-identical, and keep the batch kernel equal to
# the scalar kernel per satellite.
module HarmonicsDegreeCapTests

using Test, StaticArrays, LinearAlgebra, Random, SpaceAGORA

const SM = SpaceAGORA.SimulationModel
const PE = SM.DynamicEffectors.PerturbationEffectors
const FILE = normpath(joinpath(@__DIR__, "..", "..", "..", "data", "planets", "gravity", "EarthGGM05C.csv"))
const LPI = SMatrix{3,3,Float64,9}(1.0, 0, 0, 0, 1, 0, 0, 0, 1)
const TOL = 1e-12

earth_model(tol) = SM.GravitationalHarmonicsModel(20, 20, FILE, SM.Earth(); degree_cap_tolerance=tol)

scalar_force(model, pos) = first(PE._harmonics_scalar_force_ii(
    model, PE._make_harmonics_scratch_workspace(model), pos, 1.0, LPI))

function positions(model; n=200)
    rng = Random.Xoshiro(7)
    RE = model.reference_radius_m
    return map(radius -> RE * radius * normalize(SVector(randn(rng), randn(rng), randn(rng))),
               exp.(range(log(1.02), log(10.0); length=n)))
end

function batch_forces(model, pos)
    states = [[p[1], p[2], p[3], 0.0, 0.0, 0.0, 1.0, 0.0] for p in pos]
    slots = zeros(Float64, 6, 1, length(pos))
    ws = PE._make_harmonics_batch_workspace(model, length(pos))
    PE._harmonics_flat_batch_kernel!(slots, 1, model, states, collect(eachindex(pos)), 1, length(pos), LPI, ws)
    return [SVector(slots[1, 1, i], slots[2, 1, i], slots[3, 1, i]) for i in eachindex(pos)]
end

@testset "harmonics degree cap" begin
    full = earth_model(0.0)
    capped = earth_model(TOL)
    RE = full.reference_radius_m
    pos = positions(full)

    @testset "zero tolerance is the unchanged model" begin
        @test isempty(full.degree_cap_radii_m)
        @test all(p -> PE._harmonics_effective_degree(full, p) == 20, pos)
        @test all(scalar_force(full, p) == scalar_force(SM.GravitationalHarmonicsModel(20, 20, FILE, SM.Earth()), p) for p in pos)
    end

    @testset "the dropped tail stays within tolerance" begin
        worst = maximum(pos) do p
            norm(scalar_force(capped, p) - scalar_force(full, p)) / (full.gm_m3s2 / norm(p)^2)
        end
        println("largest relative error ", worst, " vs tolerance ", TOL)
        @test worst <= TOL
    end

    @testset "the cap engages far from the planet only" begin
        L_leo = PE._harmonics_effective_degree(capped, SVector(1.05RE, 0.0, 0.0))
        L_geo = PE._harmonics_effective_degree(capped, SVector(6.6RE, 0.0, 0.0))
        println("L_eff at 1.05 Re = ", L_leo, ", 6.6 Re = ", L_geo)
        @test L_leo == 20
        @test L_geo < 20
    end

    @testset "batch kernel matches the scalar kernel per satellite" begin
        for model in (full, capped)
            @test batch_forces(model, pos) == [scalar_force(model, p) for p in pos]
        end
    end

    @testset "near members first, far members after: the degree sort permutes and scatters correctly" begin
        mixed = [pos[1:4]; pos[end-4:end]; pos[100:103]]   # near, far, middle
        forces = batch_forces(capped, mixed)
        @test forces == [scalar_force(capped, p) for p in mixed]
        @test all(f -> any(!iszero, f), forces)
    end

    @testset "the capped batch kernel does not allocate" begin
        states = [[p[1], p[2], p[3], 0.0, 0.0, 0.0, 1.0, 0.0] for p in pos[1:4:end]]
        n = length(states)
        slots = zeros(Float64, 6, 1, n)
        ws = PE._make_harmonics_batch_workspace(capped, n)
        items = collect(1:n)
        run() = PE._harmonics_flat_batch_kernel!(slots, 1, capped, states, items, 1, n, LPI, ws)
        run()
        @test (@allocated run()) == 0
    end

    @test_throws ArgumentError earth_model(-1.0)
end

end
