# The energy-depletion control tick of different spacecraft may run at the same
# time (`control_model_threadsafe`). It must give the bits the serial tick gives.
module EDGThreadedControlTests
using Test, SpaceAGORA
const SM = SpaceAGORA.SimulationModel
const CB = SM.SimulationCallbacks

# Spacecraft that fly at different altitudes and phases through the same
# atmosphere, so every one of them gets its own heat-rate-limited command.
function configuration(n; mission_time)
    planet = SM.make_no_gram_planet(:earth)
    sats = map(1:n) do id
        altitude = 105e3 + 4e3 * id
        SM.make_three_body_spacecraft(bus_dims=(2.0, 2.0, 2.0), panel_dims=(0.02, 2.0, 1.0), bus_mass=500.0,
            panel_mass_each=10.0, panel_offset_y=2.0, id=id,
            ic=SM.InitialCondition(ra=planet.Rp_e + altitude, rp=planet.Rp_e + altitude, i=0.0, ω=0.0, Ω=0.0, ν=10.0id))
    end
    edg = SM.AerobrakingEnergyDepletionConfig(guidance_modes=(:max_energy_depletion,), max_energy_submodes=(:heat_rate, :structural_load),
        controlled_panel_links=(2, 3), heat_rate_limit_w_cm2=0.05, structural_load_limit_pa=0.5, min_alpha_rad=1e-4, max_alpha_rad=pi / 2)
    state = SM.AerobrakingEnergyDepletionState(num_sats=n)
    args = SM.SimulationConfiguration(
        simulation_settings=SM.SimulationSettings(results=false, verbose=false, generate_plots=false),
        mission_configuration=SM.MissionConfiguration(mission_type=SM.MissionTime, mission_time=mission_time, keplerian=false,
            orientation_sim=false, num_steps_to_save=25),
        environment_model=SM.EnvironmentModel(planet=planet, EI=160.0, density_model=SM.ExponentialAtmosphereModel(1e-8, 120e3, 20e3; temperature_k=200.0),
            ephemerides_model=SM.SimpleEphemeridesModel(), wind=false, topography=false,
            thermal_model=SM.MaxwellianHeat(thermal_accomodation_factor=1.0, planet=planet)),
        dynamics_model=SM.DynamicsModel(SM.SpacecraftModel[sats...], (SM.InverseSquaredGravityModel(), SM.AerodynamicCoefficientfM())),
        guidance_model=SM.GuidanceModel((SM.AerobrakingEnergyDepletionGuidanceModel(edg, state),), [1 / 3]),
        control_model=SM.ControlModel((SM.AerobrakingEnergyDepletionControlModel(edg, state),), [1 / 3]),
        initial_time=SM.InitialTime(year=2024, month=1, day=1), solver_config=SM.SolverConfig(solver_mode=:tsit5))
    return args, state
end

function solve(n, control::Symbol)
    args, state = configuration(n; mission_time=30.0)
    result = withenv("SPACEAGORA_CONTROL_CALLBACK_THREAD_THRESHOLD" => "1") do
        SpaceAGORA.ParallelProfiles.with_forced_plan(; control) do
            run_simulation(args; return_solution=true, return_solver_metadata=true, isolate_state=false)
        end
    end
    return result, state
end

@testset "EDG control ticks on several threads" begin
    n = 6
    control = args -> args.control_model.control_effectors[1]
    args, state = configuration(n; mission_time=30.0)
    @testset "declaration" begin
        @test CB.control_model_threadsafe(control(args))
        @test CB.concurrency(control(args)).reads == (:density,)
        # A BitVector shares 64-bit words between spacecraft; a Vector{Bool} does not.
        flags = (:targeting_active, :safe_low_drag, :energy_bracketing_evaluated, :heat_load_switch_solved,
            :heat_load_drag_passage_active, :heat_load_security_active)
        @test all(f -> getfield(state, f) isa Vector{Bool}, flags)
    end
    serial, serial_state = solve(n, :off)
    @test all(isfinite, serial_state.last_alpha_rad)   # every spacecraft's tick fired
    @test length(unique(serial_state.last_alpha_rad)) > 1   # and gave its own command
    threaded, threaded_state = solve(n, :on)
    @testset "serial and threaded ticks agree" begin
        @test serial.solution.u[end] == threaded.solution.u[end]
        @test serial.solution.t == threaded.solution.t
        for field in (:last_alpha_rad, :last_heat_rate_w_cm2, :last_dynamic_pressure_pa, :last_structural_load_pa, :selected_mode)
            @test getfield(serial_state, field) == getfield(threaded_state, field)
        end
    end
    if Threads.nthreads() > 1
        @test threaded.parallel_policy.threads_enabled_total > 0
    end
end
end
