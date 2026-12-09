module FacetDragModelTests
# The flat-plate facet drag force and torque, checked against closed forms with a hand-built
# planet-frame and atmosphere sample (synthetic values; no atmosphere model, SPICE or GRAM).
using Test
using LinearAlgebra
using StaticArrays
using SpaceAGORA

const SM = SpaceAGORA.SimulationModel
const EYE = SMatrix{3, 3, Float64, 9}(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0)
const ZERO3 = SVector(0.0, 0.0, 0.0)

function drag_wrench(facets; rho=1.0e-11, vel=SVector(7.5e3, 0.0, 0.0), wind=ZERO3, q_ib=SVector(0.0, 0.0, 0.0, 1.0), cd=2.2)
    root = SM.Link(root=true, m=100.0, ref_area=1.0)
    SM.add_facet!(root, facets)
    sc = SM.SpacecraftModel(links=SM.Link[root], root=root)
    x = SM.StateSample(SVector(7.0e6, 0.0, 0.0), vel, 100.0; q_ib=q_ib, spacecraft=sc)
    env = SM.EnvironmentSample(SM.Earth(); planet_frame=SM.PlanetFrameSample(EYE, SVector(7.0e6, 0.0, 0.0), vel, 6.0e5, 0.0, 0.0),
        atmosphere=SM.AtmosphereSample(rho, 900.0, wind))
    return SM.wrench(SM.FacetDragModel(drag_coefficient=cd), x, env, 0.0)
end

@testset "FacetDragModel" begin
    q = 0.5 * 1.0e-11 * 7.5e3^2

    @testset "face-on plate: F = -q Cd A u at the lever's torque" begin
        f = SM.Facet(area=2.0, normal_vector=[1.0, 0.0, 0.0], cp=[0.0, 0.3, 0.0])
        F, T = drag_wrench([f])
        @test F ≈ SVector(-q * 2.2 * 2.0, 0.0, 0.0) rtol=1e-12
        @test T ≈ cross(SVector(0.0, 0.3, 0.0), F) rtol=1e-12      # torque about the CoM, body frame
    end

    @testset "cos(theta) scaling, and facets facing away feel nothing" begin
        n = normalize(SVector(1.0, 1.0, 0.0))
        F, _ = drag_wrench([SM.Facet(area=1.0, normal_vector=collect(n))])
        @test F ≈ SVector(-q * 2.2 * dot(n, SVector(1.0, 0.0, 0.0)), 0.0, 0.0) rtol=1e-12
        @test drag_wrench([SM.Facet(area=1.0, normal_vector=[-1.0, 0.0, 0.0])]) == (ZERO3, ZERO3)
    end

    @testset "the wind changes the relative velocity" begin
        f = SM.Facet(area=1.0, normal_vector=[1.0, 0.0, 0.0])
        F, _ = drag_wrench([f]; wind=SVector(1.5e3, 0.0, 0.0))
        @test F ≈ SVector(-0.5 * 1.0e-11 * 6.0e3^2 * 2.2, 0.0, 0.0) rtol=1e-12
    end

    @testset "torque is in the body frame, force inertial" begin
        # body rotated 90 deg about z: body +y faces the inertial +x flow
        s = sqrt(0.5)
        q_ib = SVector(0.0, 0.0, s, s)
        R = SM.rot(q_ib)
        nb = R * SVector(1.0, 0.0, 0.0)            # inertial +x in body coordinates
        f = SM.Facet(area=1.0, normal_vector=collect(nb), cp=[0.0, 0.0, 0.5])
        F, T = drag_wrench([f]; q_ib=q_ib)
        @test F ≈ SVector(-q * 2.2, 0.0, 0.0) rtol=1e-12
        @test T ≈ cross(SVector(0.0, 0.0, 0.5), R * F) rtol=1e-12
    end

    @testset "non-root link: the lever is link.r + R_root_link * cp" begin
        # child link rotated 90 deg about z and offset 1 m along x from the root CoM
        s2 = sqrt(0.5)
        qc = SVector(0.0, 0.0, s2, s2)
        root = SM.Link(root=true, m=100.0, ref_area=1.0)
        child = SM.Link(root=false, m=1.0, ref_area=1.0, r=MVector(1.0, 0.0, 0.0), q=MVector(qc...))
        n_link = [0.0, -1.0, 0.0]                        # in the link frame; rotated it faces +x, into the flow
        SM.add_facet!(child, SM.Facet(area=1.0, normal_vector=n_link, cp=[0.0, 0.2, 0.0]))
        sc = SM.SpacecraftModel(links=SM.Link[root, child], root=root)
        vel = SVector(7.5e3, 0.0, 0.0)
        x = SM.StateSample(SVector(7.0e6, 0.0, 0.0), vel, 100.0; q_ib=SVector(0.0, 0.0, 0.0, 1.0), spacecraft=sc)
        env = SM.EnvironmentSample(SM.Earth(); planet_frame=SM.PlanetFrameSample(EYE, SVector(7.0e6, 0.0, 0.0), vel, 6.0e5, 0.0, 0.0),
            atmosphere=SM.AtmosphereSample(1.0e-11, 900.0, ZERO3))
        F, T = SM.wrench(SM.FacetDragModel(), x, env, 0.0)
        R_root_link = SM.rot(qc)'
        n_root = R_root_link * SVector(0.0, -1.0, 0.0)
        cosθ = dot(n_root, SVector(1.0, 0.0, 0.0))
        @test cosθ > 0.0                                  # the rotated facet faces the flow
        @test F ≈ SVector(-q * 2.2 * cosθ, 0.0, 0.0) rtol=1e-12
        lever = SVector(1.0, 0.0, 0.0) + R_root_link * SVector(0.0, 0.2, 0.0)
        @test T ≈ cross(lever, F) rtol=1e-12
    end

    @testset "no attitude: the force is still computed, no torque" begin
        f = SM.Facet(area=2.0, normal_vector=[1.0, 0.0, 0.0], cp=[0.0, 0.3, 0.0])
        root = SM.Link(root=true, m=100.0, ref_area=1.0)
        SM.add_facet!(root, f)
        sc = SM.SpacecraftModel(links=SM.Link[root], root=root)
        vel = SVector(7.5e3, 0.0, 0.0)
        x = SM.StateSample(SVector(7.0e6, 0.0, 0.0), vel, 100.0; spacecraft=sc)     # q_ib = nothing
        env = SM.EnvironmentSample(SM.Earth(); planet_frame=SM.PlanetFrameSample(EYE, SVector(7.0e6, 0.0, 0.0), vel, 6.0e5, 0.0, 0.0),
            atmosphere=SM.AtmosphereSample(1.0e-11, 900.0, ZERO3))
        F, T = SM.wrench(SM.FacetDragModel(), x, env, 0.0)
        @test F ≈ SVector(-q * 2.2 * 2.0, 0.0, 0.0) rtol=1e-12
        @test T == ZERO3
    end

    @testset "no density, no facets, bad coefficient" begin
        f = SM.Facet(area=1.0, normal_vector=[1.0, 0.0, 0.0])
        @test drag_wrench([f]; rho=0.0) == (ZERO3, ZERO3)
        @test_throws ArgumentError SM.FacetDragModel(drag_coefficient=-1.0)
    end
end
end # module
