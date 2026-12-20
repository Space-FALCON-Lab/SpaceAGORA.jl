# The central body's GM follows its gravity coefficient file (the file's header
# or an explicit `gm_m3s2`); third-body GMs keep following the ephemeris.
module CentralGMFollowsGravityFileTests

using Test
using SpaceAGORA

const SM = SpaceAGORA.SimulationModel
const REPO_ROOT = normpath(joinpath(@__DIR__, "..", "..", ".."))
const SPICE_PATH = joinpath(REPO_ROOT, "data", "GRAMSuite.jl", "GRAM Suite 2.0", "SPICE")
const GM_DIR = joinpath(REPO_ROOT, "data", "planets", "spice")

if isfile(joinpath(SPICE_PATH, "pck", "pck00011.tpc"))
    # BODY399_GM of NAIF gm_de431.tpc, the DE430 set the default planetary kernel takes, in m^3/s^2.
    de431_earth_gm = parse(Float64, match(r"BODY399_GM\s*=\s*\(\s*([-+0-9.eE]+)",
                                          read(joinpath(GM_DIR, "gm_de431.tpc"), String))[1]) * 1e9
    @testset "the gravity file's GM replaces the planet's, third bodies keep the ephemeris GM" begin
        earth = SM.Earth("", SPICE_PATH)
        file = joinpath(REPO_ROOT, "data", "planets", "gravity", "egm96.csv")
        harmonics = SM.GravitationalHarmonicsModel(4, 0, file, earth)
        @test harmonics.gm_m3s2 == 3.986004415e14
        @test earth.μ ≈ de431_earth_gm rtol=1e-13
        @test earth.μ != harmonics.gm_m3s2

        spacecraft = make_three_body_spacecraft(
            bus_dims=(2.0, 2.0, 2.0), panel_dims=(0.01, 2.0, 1.0), bus_mass=500.0,
            panel_mass_each=10.0, panel_offset_y=2.0,
            ic=InitialCondition(ra=earth.Rp_e + 500e3, rp=earth.Rp_e + 500e3, i=45.0, ω=0.0, Ω=0.0, ν=0.0))
        configure(effectors) = make_example_config(planet=earth, spacecraft=spacecraft, mission_time=100.0,
            initial_time=InitialTime(2025, 1, 1, 0, 0, 0.0), dynamic_effectors=effectors,
            ephemerides_model=SimpleEphemeridesModel(), results=false, verbose=false)
        aligned = SpaceAGORA.SimulationEngine._with_central_gravity_gm(configure((harmonics,)))
        @test aligned.environment_model.planet.μ == harmonics.gm_m3s2
        @test earth.μ ≈ de431_earth_gm rtol=1e-13  # the caller's planet is not modified

        # a model without the central term, or no harmonics at all, leaves the planet alone
        off = SM.GravitationalHarmonicsModel(4, 0, file, earth; include_central=false)
        for effectors in ((off,), (SM.InverseSquaredGravityModel(),))
            @test SpaceAGORA.SimulationEngine._with_central_gravity_gm(configure(effectors)).environment_model.planet.μ == earth.μ
        end
        # the third-body Earth GM is the ephemeris's, not the loaded file's
        @test SM.DynamicEffectors.PerturbationEffectors._resolve_third_body_mu("Earth") ≈ de431_earth_gm rtol=1e-13
    end
else
    @info "SPICE kernels not linked; skipping the central-body GM tests"
end

end # module CentralGMFollowsGravityFileTests
