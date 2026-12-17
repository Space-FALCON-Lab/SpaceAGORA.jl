# What one derivative evaluation allocates in a run with the EDG control model and
# a bound attitude controller per spacecraft. A campaign runs this evaluation on
# many threads at once, and heap allocation in it becomes stop-the-world garbage
# collection. The control effectors form a heterogeneous tuple that the evaluation
# indexes at run time, so a controller type whose values are copied out of a
# tuple (an immutable struct with reference fields) allocates on every read.
module EDGRhsAllocationTests
using Test, StaticArrays, SpaceAGORA, OrdinaryDiffEq
import .._edg_test_context
const SM = SpaceAGORA.SimulationModel
const SE = SpaceAGORA.SimulationEngine
const CH = SM.ControlHooks
const CB = SM.SimulationCallbacks

function configuration(n; mission_time)
    planet = SM.make_no_gram_planet(:earth)
    sats = map(1:n) do id
        sc = SM.make_three_body_spacecraft(bus_dims=(2.0, 2.0, 2.0), panel_dims=(0.02, 2.0, 1.0), bus_mass=500.0,
            panel_mass_each=10.0, panel_offset_y=2.0, id=id,
            ic=SM.InitialCondition(ra=planet.Rp_e + 120e3, rp=planet.Rp_e + 120e3, i=0.0, ω=0.0, Ω=0.0, ν=10.0id))
        pid = CH.QuaternionPIDAttitudeControlModel(inertia=SMatrix{3, 3, Float64, 9}(sc.root.inertia),
            kw=fill(-4.0, 3), kq=fill(-1.0, 3), ki=zeros(3))
        sc.control = SM.ControlModel((pid,), [1.0])
        sc
    end
    edg = SM.AerobrakingEnergyDepletionConfig(guidance_modes=(:max_energy_depletion,), max_energy_submodes=(:heat_rate, :structural_load),
        controlled_panel_links=(2, 3), heat_rate_limit_w_cm2=0.15, structural_load_limit_pa=0.5, min_alpha_rad=1e-4, max_alpha_rad=pi / 2)
    state = SM.AerobrakingEnergyDepletionState(num_sats=n)
    return SM.SimulationConfiguration(
        simulation_settings=SM.SimulationSettings(results=false, verbose=false, generate_plots=false),
        mission_configuration=SM.MissionConfiguration(mission_type=SM.MissionTime, mission_time=mission_time, keplerian=false,
            orientation_sim=true, num_steps_to_save=25),
        environment_model=SM.EnvironmentModel(planet=planet, EI=160.0, density_model=SM.ExponentialAtmosphereModel(1e-8, 120e3, 20e3; temperature_k=200.0),
            ephemerides_model=SM.SimpleEphemeridesModel(), wind=false, topography=false,
            thermal_model=SM.MaxwellianHeat(thermal_accomodation_factor=1.0, planet=planet)),
        dynamics_model=SM.DynamicsModel(SM.SpacecraftModel[sats...], (SM.InverseSquaredGravityModel(), SM.AerodynamicCoefficientfM())),
        guidance_model=SM.GuidanceModel((SM.AerobrakingEnergyDepletionGuidanceModel(edg, state),), [1 / 3]),
        control_model=SM.ControlModel((SM.AerobrakingEnergyDepletionControlModel(edg, state),), [1 / 3]),
        initial_time=SM.InitialTime(year=2024, month=1, day=1), solver_config=SM.SolverConfig(solver_mode=:tsit5))
end

# The integrator at the end of a short run, taken from a callback.
function integrator_after_run(args)
    held = Ref{Any}(nothing)
    probe = SE.DiffEqBase.DiscreteCallback((u, t, i) -> (held[] = i; false), i -> nothing; save_positions=(false, false))
    run_simulation(args; extra_callbacks=(probe,))
    return held[]
end

@testset "One derivative evaluation with mixed controllers" begin
    integrator = integrator_after_run(configuration(4; mission_time=2.0))
    u, p, t = integrator.u, integrator.p, Float64(integrator.t)
    du = similar(u)
    SE.spacecraft_dynamics!(du, u, p, t)
    bytes = @allocated SE.spacecraft_dynamics!(du, u, p, t)
    @info "derivative evaluation, 4 spacecraft, EDG model and 4 attitude controllers" bytes
    # Left: the type-erased call that applies the controllers (a boxed state view and
    # result, the wheel-torque accumulator), the parallel policy's decision record,
    # and the orientation rate vector. Each is a few hundred bytes per evaluation;
    # without this change the EDG model alone was 2 KB.
    @test bytes <= 1200
end

@testset "The planet constants a kernel reads" begin
    for planet in (SM.make_no_gram_planet(:earth), SM.Mars())
        values = SM.EDGServices._planet_values(planet)
        @test values.μ == planet.μ && values.name == planet.name && values.g_ref == planet.g_ref
        @test @allocated(SM.EDGServices._planet_values(planet)) == 0
    end
end

@testset "Walking the dynamic effectors copies none of them" begin
    planet = SM.Mars()
    effectors = (SM.NBodyGravityModel(body_names=("Sun",), primary_body_name="Mars", planet=planet),
        SM.InverseSquaredJ2GravityModel(), SM.AerodynamicCoefficientfM())
    atmosphere(e) = SE._wrench_method_available(e) && SM.environment_requirements(e).atmosphere
    @test SE._any_effector(atmosphere, effectors)
    @test @allocated(SE._any_effector(atmosphere, effectors)) == 0
    @test !SE._any_effector(atmosphere, effectors[1:2])
end

# The observer interpolates the dense output of every accepted step. It used to
# allocate those states and a closure over the environment model each time.
@testset "The EDG heat observer's cost per accepted step" begin
    function solve_with(observer; every_step=false)
        c = _edg_test_context(heat_load_limit_j_cm2=30.0)
        c.u.sc[1].pos .= [c.args.environment_model.planet.Rp_e + 140000.0, 0, 0]
        c.u.sc[1].vel .= [1000.0, 0, 0]
        c.u.sc[1].heat_loads .= 0.0
        CH._edg_initialize_heat_accounting!(c.args, c.u, 0.0)
        function rhs!(du, u, p, t)
            fill!(du, 0.0)
            du.sc[1].pos .= u.sc[1].vel
            du.sc[1].heat_loads .= [0.0, 1.0, 2.0]
        end
        # An effect on every step, as a periodic GNC model has, is wrapped by the observer.
        every = SE.DiffEqBase.DiscreteCallback((u, t, i) -> true, i -> nothing; save_positions=(false, false))
        raw = every_step ? SE.DiffEqBase.CallbackSet(CB.get_drag_state_callback(1), every) :
            SE.DiffEqBase.CallbackSet(CB.get_drag_state_callback(1))
        callback = observer ? CB._edg_observe_heat_callbacks(raw, 1) : raw
        return solve(ODEProblem(rhs!, copy(c.u), (0.0, 40.0), c.p), Tsit5(); callback, dtmax=0.17, reltol=1e-10, abstol=1e-10)
    end
    solve_with(true); solve_with(false)
    with = @allocated solve_with(true)
    without = @allocated solve_with(false)
    steps = length(solve_with(true).t)
    per_step = (with - without) / steps
    @info "heat observer bytes per accepted step" bytes = per_step
    @test per_step < 600

    solve_with(true; every_step=true); solve_with(false; every_step=true)
    with = @allocated solve_with(true; every_step=true)
    without = @allocated solve_with(false; every_step=true)
    steps = length(solve_with(true; every_step=true).t)
    per_step_with_effect = (with - without) / steps
    @info "heat observer bytes per accepted step with an effect on every step" bytes = per_step_with_effect
    # What wrapping one effect adds, compared with the observer alone, not an
    # absolute bound: the absolute cost differs by environment (about 390 B locally
    # and 510 B in CI), while the added cost stays small. Copying the state and the
    # sides vector per effect, as before, added 264 B here; the buffers add 63 B
    # locally and 100 B in CI.
    @test per_step_with_effect - per_step < 180
end

end
