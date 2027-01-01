module EphemerisTableConsumersTests
# Callbacks and EDG queries read the planet frame from the same table as the
# right-hand side. The table here is synthetic and deliberately unlike the
# simple ephemerides model's frame, so a consumer that bypasses it is caught by
# a large difference rather than by a tolerance.
using Test
using LinearAlgebra
using StaticArrays
using SpaceAGORA
using SpaceAGORA.SimulationModel

const SM = SpaceAGORA.SimulationModel
const SE = SpaceAGORA.SimulationEngine
const CB = SM.SimulationCallbacks
const PE = SM.DynamicEffectors.PerturbationEffectors

function config()
    planet = SM.Earth()
    root = Link(root=true, m=500.0, ref_area=12.0)
    ic = InitialCondition(ra=planet.Rp_e + 400.0e3, rp=planet.Rp_e + 150.0e3,
        i=53.0, ω=20.0, Ω=40.0, ν=-10.0)
    sc = SpacecraftModel(Joint[], [root], root, true, 500.0, 0.0, root.inertia, 0, 0, ic, 1)
    return SimulationConfiguration(
        simulation_settings=SimulationSettings(results=false, verbose=false,
            generate_plots=false, normalize=false, save_csv=false),
        mission_configuration=MissionConfiguration(MissionTime, true, 1, 20.0, false, 20, 2.0),
        environment_model=EnvironmentModel(planet=planet, EI=600.0,
            density_model=SM.NoAtmosphereModel(),
            thermal_model=MaxwellianHeat(thermal_accomodation_factor=1.0, planet=planet),
            topography=false, wind=false, ephemerides_model=SimpleEphemeridesModel()),
        dynamics_model=DynamicsModel([sc], (InverseSquaredGravityModel(),)),
        guidance_model=GuidanceModel(guidance_effectors=(), guidance_rates=Float64[]),
        navigation_model=NavigationModel(navigation_effectors=(), navigation_rates=Float64[]),
        control_model=ControlModel(control_effectors=(), control_rates=Float64[]),
        initial_time=InitialTime(year=2020, month=1, day=1, hour=0, minute=0, second=0.0),
    )
end

@testset "callbacks and EDG queries read the frame table the right-hand side reads" begin
    args = config()
    planet = args.environment_model.planet
    model = args.environment_model.ephemerides_model
    p = SM.ODEParams(n_sats=1, args=args)
    et0 = SM.ephemerides_epoch_seconds(model, args.initial_time)
    p.shared_buffers.et_start[] = et0

    spin = 3 * planet.ω[3]   # a spin the simple model does not have
    quat(et) = SVector{4, Float64}(0.0, 0.0, sin(0.5 * spin * (et - et0)), cos(0.5 * spin * (et - et0)))
    ets = collect(et0 .+ (-60.0:30.0:300.0))
    p.shared_buffers.planet_frame_ephemeris_cache[] = SM.PlanetFrameEphemerisCache(ets, quat.(ets))

    u = SE.build_initial_conditions(args)
    pos = SVector{3, Float64}(u.sc[1].pos)
    vel = SVector{3, Float64}(u.sc[1].vel)
    sample = SE.build_state_sample(u.sc[1], args.dynamics_model.spacecraft[1],
        args.mission_configuration.orientation_sim, 1)
    integrator = (p=p,)

    for t in (0.0, 7.3, 15.0)
        et = et0 + t
        table_frame = PE._planet_lpi_from_cache(p.shared_buffers.planet_frame_ephemeris_cache[], et)
        @test norm(table_frame - SM.EphemeridesModels.ephemerides_frame_lpi(model, planet, et)) > 1e-3

        rhs = SE.sample_planet_frame(sample, p, 1, t)
        @test rhs.l_pi == table_frame
        @test SM.EDGServices._edg_planet_frame_lpi(p, t) == table_frame

        # Planet-fixed state: identical to the right-hand side's, to the bit.
        @test SM.EDGServices._edg_planet_fixed_state(p, pos, vel, t) == (rhs.pos_pp, rhs.vel_pp)
        @test SM.EDGServices._prediction_query(p, Val(:frame_state), pos, vel, t) == (rhs.pos_pp, rhs.vel_pp)
        @test CB._touchdown_fixed_state(u, t, p, 1) == (rhs.pos_pp, rhs.vel_pp)

        # Saved latitude and longitude are those of the right-hand side's position.
        @test CB._save_latitude_deg(1, u, t, integrator)[1] == rad2deg(rhs.lat_rad)
        @test CB._save_longitude_deg(1, u, t, integrator)[1] == rad2deg(rhs.lon_rad)
    end

    # One snapshot computes the geodetic fields together, and each column equals
    # its getter called alone, for any subset and order of the three fields.
    alone = [CB.GeodeticColumn(1, k)(u, 7.3, integrator) for k in 1:3]
    field(name, k) = CB.SaveField(name, CB.GeodeticColumn(1, k); per_satellite=true)
    all_three = [field(:altitude, 1), field(:latitude_deg, 2), field(:longitude_deg, 3)]
    snapshot = CB._save_snapshot(all_three, u, 7.3, integrator)
    @test [snapshot[:altitude], snapshot[:latitude_deg], snapshot[:longitude_deg]] == alone
    reordered = CB._save_snapshot([field(:longitude_deg, 3), field(:altitude, 1)], u, 7.3, integrator)
    @test reordered[:longitude_deg] == alone[3] && reordered[:altitude] == alone[1]
    @test CB._save_snapshot([field(:latitude_deg, 2)], u, 7.3, integrator)[:latitude_deg] == alone[2]
    @test length(unique(objectid.((snapshot[:altitude], snapshot[:latitude_deg], snapshot[:longitude_deg])))) == 3
end

end # module
