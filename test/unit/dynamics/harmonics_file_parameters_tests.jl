# The harmonic potential uses the GM and reference radius the coefficient file
# declares (not the planet's), a file without them is an error, and Earth's GM
# is the JPL DE430 value wherever no GM kernel of a loaded ephemeris supplies it.
module HarmonicsFileParametersTests

using Test, StaticArrays, SpaceAGORA

const SM = SpaceAGORA.SimulationModel
const PE = SM.DynamicEffectors.PerturbationEffectors
const GRAVITY_DIR = normpath(joinpath(@__DIR__, "..", "..", "..", "data", "planets", "gravity"))
const DE430_EARTH_GM = 3.98600435436096e14  # 398600.435436096 km^3/s^2, NAIF gm_de431.tpc BODY399_GM
const POS = SVector(7.0e6, 1.0e6, 2.0e6)
const LPI = SMatrix{3,3,Float64,9}(1.0, 0, 0, 0, 1, 0, 0, 0, 1)

function write_file(dir, name; gm=nothing, radius=nothing)
    path = joinpath(dir, name)
    open(path, "w") do io
        gm === nothing || println(io, "# gm_m3s2: $gm")
        radius === nothing || println(io, "# reference_radius_m: $radius")
        print(io, "degree,order,C,S\n0,0,1.0,0.0\n1,0,0.0,0.0\n2,0,-0.0004841653717,0.0\n")
    end
    return path
end

force(model) = first(PE._harmonics_scalar_force_ii(model, PE._make_harmonics_scratch_workspace(model),
                                                  POS, 1.0, LPI))

@testset "harmonics file GM and radius" begin
    earth = SM.Earth()
    mktempdir() do dir
        model = PE.GravitationalHarmonicsModel(2, 0, write_file(dir, "a.csv"; gm=3.0e14, radius=6.4e6), earth)
        @test model.gm_m3s2 == 3.0e14
        @test model.reference_radius_m == 6.4e6

        @test_throws ArgumentError PE.GravitationalHarmonicsModel(2, 0, write_file(dir, "nogm.csv"; radius=6.4e6), earth)
        @test_throws ArgumentError PE.GravitationalHarmonicsModel(2, 0, write_file(dir, "nor.csv"; gm=3.0e14), earth)
        # explicit keywords stand in for a missing header
        explicit = PE.GravitationalHarmonicsModel(2, 0, write_file(dir, "none.csv"), earth;
                                                  gm_m3s2=3.0e14, reference_radius_m=6.4e6)
        @test explicit.gm_m3s2 == 3.0e14

        # central and harmonic terms both scale with the file's GM, and not with the planet's
        a1 = force(PE.GravitationalHarmonicsModel(2, 0, write_file(dir, "g1.csv"; gm=3.0e14, radius=6.4e6), earth))
        a2 = force(PE.GravitationalHarmonicsModel(2, 0, write_file(dir, "g2.csv"; gm=6.0e14, radius=6.4e6), earth))
        @test a2 ≈ 2 .* a1 rtol=1e-12
        # the reference radius changes the harmonic term only
        a3 = force(PE.GravitationalHarmonicsModel(2, 0, write_file(dir, "r2.csv"; gm=3.0e14, radius=6.0e6), earth))
        @test !isapprox(a3, a1; rtol=1e-9)
    end
end

@testset "shipped coefficient files declare GM and radius" begin
    for f in filter(f -> endswith(f, ".csv"), readdir(GRAVITY_DIR))
        md = PE._read_harmonics_source_metadata(joinpath(GRAVITY_DIR, f))
        @test haskey(md, "gm_m3s2") && haskey(md, "reference_radius_m")
    end
end

@testset "Earth GM is DE430 without a GM kernel" begin
    @test SM.Earth().μ == DE430_EARTH_GM
    # With the DE430 GM kernel furnished by an earlier SPICE-backed planet in the
    # same process, the value is the kernel's, which differs in the last digit.
    @test PE._resolve_third_body_mu("Earth") ≈ DE430_EARTH_GM rtol=1e-13
end

# The GRAM bundle's de_403_masses.tpc has BODY399_GM = 398600.436 km^3/s^2; with the
# default DE430 planetary kernel a SPICE-backed Earth carries the DE430 value
# from gm_de431.tpc instead.
@testset "SPICE-backed Earth takes the DE430 GM" begin
    spice = joinpath(@__DIR__, "..", "..", "..", "data", "GRAMSuite.jl", "GRAM Suite 2.0", "SPICE")
    if isfile(joinpath(spice, "pck", "pck00011.tpc"))
        @test SM.Earth("", spice).μ ≈ DE430_EARTH_GM rtol=1e-13
    else
        @info "SPICE kernels not linked; skipping the SPICE-backed Earth GM test"
    end
end

end
