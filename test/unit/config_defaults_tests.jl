module ConfigDefaultsTests
# GuidanceModel/NavigationModel/ControlModel and the matching SimulationConfiguration
# fields default to the empty model, and omitting them changes nothing.
using Test
using SpaceAGORA
using SpaceAGORA.SimulationModel

function cd_config(; gnc=NamedTuple())
    planet = Earth()
    root = Link(root=true, m=500.0, ref_area=12.0)
    ic = InitialCondition(ra=planet.Rp_e + 700.0e3, rp=planet.Rp_e + 600.0e3,
        i=53.0, ω=0.0, Ω=10.0, ν=0.0)
    sc = SpacecraftModel(Joint[], [root], root, true, 500.0, 0.0, root.inertia, 0, 0, ic, 1)
    return SimulationConfiguration(;
        simulation_settings=SimulationSettings(results=false, verbose=false,
            generate_plots=false, normalize=false, save_csv=false),
        mission_configuration=MissionConfiguration(MissionTime, true, 1, 300.0, false, 20, 2.0),
        environment_model=EnvironmentModel(planet=planet, EI=600.0,
            density_model=NoAtmosphereModel(),
            thermal_model=MaxwellianHeat(thermal_accomodation_factor=1.0, planet=planet),
            topography=false, wind=false, ephemerides_model=SimpleEphemeridesModel()),
        dynamics_model=DynamicsModel([sc], (InverseSquaredGravityModel(),)),
        initial_time=InitialTime(year=2020, month=1, day=1, hour=0, minute=0, second=0.0),
        integration_tolerances=IntegrationTolerances(reltol_orbit=1e-10, abstol_orbit=1e-10,
            dt_max_orbit=1.0),
        gnc...)
end

function cd_final_state(args)
    recorder = TrajectoryRecorder(args; capacity=1)
    result = withenv("SPACEAGORA_RHS_CALIBRATE" => "off", "SPACEAGORA_RHS_IDENTIFY" => "0") do
        run_simulation(args; isolate_state=false, return_solver_metadata=true,
            visualization=false, extra_callbacks=(get_trajectory_recorder_callback(recorder),))
    end
    @test result.retcode == "Success"
    return (copy(trajectory_positions(recorder)), copy(trajectory_velocities(recorder)))
end

@testset "ConfigDefaults" begin
    @testset "zero-argument GNC models are empty and unshared" begin
        for (m, eff, rates) in ((GuidanceModel(), :guidance_effectors, :guidance_rates),
                (NavigationModel(), :navigation_effectors, :navigation_rates),
                (ControlModel(), :control_effectors, :control_rates))
            @test getfield(m, eff) === ()
            @test isempty(getfield(m, rates))
            @test getfield(Base.typename(typeof(m)).wrapper(), rates) !== getfield(m, rates)
        end
        @test GuidanceModel(guidance_effectors=(), guidance_rates=Float64[]) isa GuidanceModel
        @test_throws ArgumentError GuidanceModel(guidance_effectors=(), guidance_rates=[1.0])
    end

    @testset "omitting GNC models matches explicit empty models bit-for-bit" begin
        explicit = cd_config(gnc=(
            guidance_model=GuidanceModel(guidance_effectors=(), guidance_rates=Float64[]),
            navigation_model=NavigationModel(navigation_effectors=(), navigation_rates=Float64[]),
            control_model=ControlModel(control_effectors=(), control_rates=Float64[])))
        omitted = cd_config()
        @test typeof(omitted) == typeof(explicit)
        @test cd_final_state(omitted) == cd_final_state(explicit)
    end
end

# The default kernel folder is found from any working directory, so a process worker
# started elsewhere still furnishes SPICE kernels.
@testset "default SPICE path does not depend on the working directory" begin
    Planets = SpaceAGORA.SimulationModel.Planets
    relative = "data/GRAMSuite.jl/GRAM Suite 2.0/SPICE"
    packaged = joinpath(pkgdir(SpaceAGORA), relative)
    mktempdir() do tmp
        cd(tmp) do
            @test Planets.default_spice_path() == packaged
            @test Earth("") isa Planets.Earth
            @test Mars("") isa Planets.Mars
            mkpath(relative)
            @test Planets.default_spice_path() == joinpath(realpath(tmp), relative)
        end
    end
    # A relative path and its absolute form name one cache entry.
    Earth("", Planets.default_spice_path())
    entries = length(Planets._EARTH_CACHE)
    Earth("", relpath(Planets.default_spice_path()))
    @test length(Planets._EARTH_CACHE) == entries
end
# A run writes its planet's L_PI at every step, so solves that overlap in one process
# (threads of a campaign) must not share a planet: a write through one planet must
# not show in the planet another caller got for the same body.
@testset "each planet constructor call owns its frame" begin
    Planets = SpaceAGORA.SimulationModel.Planets
    for make in (Planets.Earth, Planets.Mars, Planets.Venus, Planets.Titan, Planets.Moon)
        first_planet = make("")
        second_planet = make("")
        before = copy(second_planet.L_PI)
        first_planet.L_PI .= 7.0
        @test second_planet.L_PI == before
        @test make("").L_PI == before
    end
end
# The gravity-harmonics model is cached per planet constants, so solves that each build
# their own planet still share one parsed coefficient table.
@testset "harmonics model cache is shared across planets of one body" begin
    file = joinpath(pkgdir(SpaceAGORA), "data", "planets", "gravity", "EarthGGM05C.csv")
    first_model = GravitationalHarmonicsModel(4, 4, file, Earth(""))
    @test GravitationalHarmonicsModel(4, 4, file, Earth("")) === first_model
    # A planet whose constants differ gets its own model, whatever its constants hash to.
    other = Earth(μ=Earth("").μ * 1.001)
    other_model = GravitationalHarmonicsModel(4, 4, file, other)
    @test other_model !== first_model
    @test other_model.planet.μ == other.μ
    @test GravitationalHarmonicsModel(4, 4, file, Earth("")).planet.μ == Earth("").μ
end
end
