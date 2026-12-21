# Live check of WAMIPEAtmosphereModel against real NOAA WAM-IPE data. It needs
# network access (each 10-minute WAM-IPE file is tens of MB and downloads on
# first use into WamIPEDensity's cache) and a WamIPEDensity release that is
# compatible with the current SpaceAGORA dependencies (0.9.6 or later), so CI
# does not run it. Run it from this directory:
#
#   julia --project=. -e 'using Pkg; Pkg.instantiate()'
#   julia --project=. runtests.jl
using Test
using Dates
using StaticArrays
using LinearAlgebra
using SpaceAGORA
using WamIPEDensity

const SimulationModel = SpaceAGORA.SimulationModel
const EARTH = make_no_gram_planet(:earth)
const START = InitialTime(year=2025, month=6, day=6, hour=12, minute=0, second=0.0)
const ALT_M = 500.0e3

function leo_config(density_model; mission_time)
    root = Link(root=true, m=100.0, ref_area=10.0)
    ic = InitialCondition(ra=EARTH.Rp_e + ALT_M, rp=EARTH.Rp_e + ALT_M, i=30.0, ω=0.0, Ω=0.0, ν=0.0)
    spacecraft = SpacecraftModel(Joint[], [root], root, true, 100.0, 0.0, root.inertia, 0, 0, ic, 1)
    return SimulationConfiguration(
        simulation_settings=SimulationSettings(results=false, verbose=false, generate_plots=false, normalize=false),
        mission_configuration=MissionConfiguration(
            mission_type=MissionTime, keplerian=false, number_of_orbits=1,
            mission_time=mission_time, orientation_sim=false, num_steps_to_save=1000),
        environment_model=EnvironmentModel(
            planet=EARTH, EI=120.0, density_model=density_model,
            ephemerides_model=SimpleEphemeridesModel(),
            thermal_model=MaxwellianHeat(thermal_accomodation_factor=1.0, planet=EARTH),
            topography=false, wind=false),
        dynamics_model=DynamicsModel([spacecraft], (InverseSquaredJ2GravityModel(), AerodynamicCoefficientfM())),
        guidance_model=GuidanceModel(guidance_effectors=(), guidance_rates=Float64[]),
        navigation_model=NavigationModel(navigation_effectors=(), navigation_rates=Float64[]),
        control_model=ControlModel((), Float64[]),
        initial_time=START,
    )
end

function final_position(density_model; mission_time)
    sol = run_simulation(leo_config(density_model; mission_time); return_solution=true)
    @test string(sol.retcode) == "Success"
    pos = sol.u[end].sc[1].pos
    return SVector{3, Float64}(pos[1], pos[2], pos[3])
end

@testset "WAMIPEAtmosphereModel live WAM-IPE data" begin
    model = WAMIPEAtmosphereModel(WAMInterpolator())

    @testset "getDensity matches WamIPEDensity.get_density" begin
        p = (args=(initial_time=START,),)
        lat, lon = deg2rad(20.0), deg2rad(-75.0)
        rho, T, wind = getDensity(model, ALT_M, lat, lon, 0.0, false, p)
        expected = WamIPEDensity.get_density(WAMInterpolator(), DateTime(2025, 6, 6, 12, 0, 0), 20.0, -75.0, 500.0)
        @test rho == expected
        @test isfinite(rho) && rho > 0.0
        @test wind == SVector{3, Float64}(0.0, 0.0, 0.0)
        @info "WAM-IPE density at 500 km" rho T
    end

    @testset "a short LEO run queries the model" begin
        t_run = @elapsed pos_wam = final_position(model; mission_time=900.0)
        @info "WAM-IPE LEO run" seconds=t_run
        pos_vacuum = final_position(NoAtmosphereModel(); mission_time=900.0)
        @test all(isfinite, pos_wam)
        @test norm(pos_wam - pos_vacuum) > 0.1
    end
end
