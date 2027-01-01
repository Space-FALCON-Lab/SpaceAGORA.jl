module ReusedDerivativeTests
# Tsit5 starts a step from the derivative its last stage computed, unless a
# callback that fired says the derivative changed. The planet-frame update and
# the solve-width search fire at every accepted step and change nothing the
# right-hand side reads, so they leave that derivative alone, but only when no
# component the right-hand side calls could read the frame the planet-frame
# update rewrites (`planet.L_PI`).
using Test
using StaticArrays
using SpaceAGORA
const SM = SpaceAGORA.SimulationModel
const CB = SM.SimulationCallbacks
const DE = CB.DiffEqBase

const PLANET = SM.make_no_gram_planet(:earth)

# One spacecraft in vacuum for 10 minutes: a few dozen accepted steps.
function configuration(effectors=(SM.InverseSquaredJ2GravityModel(),))
    root = SM.Link(root=true, m=500.0, ref_area=4.0)
    spacecraft = SM.SpacecraftModel(SM.Joint[], [root], root, true, 500.0, 0.0, root.inertia, 0, 0,
        SM.InitialCondition(a=PLANET.Rp_e + 4.0e5, e=0.0, i=53.0, Ω=0.0, ω=0.0, ν=0.0), 1)
    return SM.make_example_config(planet=PLANET, spacecraft=spacecraft, mission_time=600.0,
        initial_time=SM.InitialTime(year=2020, month=1, day=1, hour=0, minute=0, second=0.0),
        dynamic_effectors=effectors, density_model=SM.NoAtmosphereModel(),
        ephemerides_model=SM.SimpleEphemeridesModel(), orientation_sim=false, keplerian=true,
        verbose=false, results=false, results_directory=mktempdir(),
        solver_config=SolverConfig(solver_mode=:tsit5))
end

# A callback that fires at every step and, saying nothing about the derivative,
# counts as a change: the solver evaluates the derivative again after each step.
forcing_callback() = DE.DiscreteCallback((u, t, integrator) -> true, integrator -> nothing;
    save_positions=(false, false))

solve(args; extra_callbacks=()) = run_simulation(args; return_solution=true, extra_callbacks=extra_callbacks)

# A user effector that reads the planet's current frame, as its hook may.
struct FrameReader <: SpaceAGORA.AbstractForceTorqueModel end
SpaceAGORA.wrench(::FrameReader, x::StateSample, env::EnvironmentSample, t::Float64) =
    (SVector(0.0, 0.0, 0.0) * env.planet.L_PI[1, 1], SVector(0.0, 0.0, 0.0))

@testset "the derivative is reused across steps" begin
    @testset "a vacuum run ends on the same bits with fewer evaluations" begin
        reused = solve(configuration())
        forced = solve(configuration(); extra_callbacks=(forcing_callback(),))
        @test reused.t == forced.t
        @test reused.u[end] == forced.u[end]
        @test reused.stats.nf < forced.stats.nf
    end

    # A step that lands on a stop time ends there by rounding, a few ulp from where
    # its last stage was evaluated, so that derivative must not be reused.
    @testset "a run with stop times that only silent callbacks use ends on the same bits" begin
        stops(; declares) = DE.DiscreteCallback((u, t, integrator) -> true,
            integrator -> (declares || DE.derivative_discontinuity!(integrator, false); nothing);
            initialize=(cb, u, t, integrator) -> foreach(k -> DE.add_tstop!(integrator, 7.1 * k), 1:80),
            save_positions=(false, false))
        reused = solve(configuration(); extra_callbacks=(stops(declares=false),))
        forced = solve(configuration(); extra_callbacks=(stops(declares=true),))
        @test reused.t == forced.t
        @test reused.u[end] == forced.u[end]
        @test reused.stats.nf < forced.stats.nf
    end

    @testset "an effector that may read planet.L_PI keeps the evaluation" begin
        reader = solve(configuration((SM.InverseSquaredJ2GravityModel(), FrameReader())))
        forced = solve(configuration((SM.InverseSquaredJ2GravityModel(), FrameReader()));
            extra_callbacks=(forcing_callback(),))
        @test reader.stats.nf == forced.stats.nf
        @test reader.u[end] == forced.u[end]
    end
end

# Stand-ins for the run's parameters: the audit reads only these fields.
function audited(args; effectors=args.dynamics_model.dynamic_effectors, controls=(),
        density=args.environment_model.density_model, thermal=args.environment_model.thermal_model,
        ephemerides=args.environment_model.ephemerides_model, contacts=(), interlinks=nothing,
        spacecraft=args.dynamics_model.spacecraft)
    env = args.environment_model
    return (; args=(;
        dynamics_model=(; dynamic_effectors=effectors, spacecraft),
        control_model=(; control_effectors=controls),
        environment_model=(; planet=env.planet, density_model=density, thermal_model=thermal, ephemerides_model=ephemerides),
        contact_models=contacts, interlink_model=interlinks))
end

struct UserControl <: SpaceAGORA.AbstractControlEffectorModel end
struct UserDensity <: SpaceAGORA.AbstractDensityModel end
struct UserThermal <: SpaceAGORA.AbstractThermalModel end
struct UserEphemerides <: SpaceAGORA.AbstractEphemeridesModel end
struct UserContact end
struct UserLink <: SpaceAGORA.AbstractInterlink end
struct UserActuator <: SpaceAGORA.AbstractActuator end
struct UserSource <: SpaceAGORA.AbstractDataSource end
@testset "the audit of what the right-hand side calls" begin
    cannot_read(p) = CB._rhs_cannot_read_planet_lpi(p)
    args = configuration()

    @testset "the package's own components pass" begin
        @test cannot_read(audited(args))
        @test cannot_read(audited(args; controls=(SM.SolarPanelAngleOfAttackControlModel(),)))
        links = SM.InterlinkModel()
        push!(links.graph.edge_properties, LaserMomentumLink())
        @test cannot_read(audited(args; interlinks=links))
    end

    @testset "a user's type inside a type of the package or Base fails too" begin
        @test CB._is_built_in_type(Base.RefValue{Float64})
        @test !CB._is_built_in_type(Base.RefValue{FrameReader})
        @test !CB._is_built_in_type(Tuple{Float64, Vector{FrameReader}})
        @test !CB._is_built_in_type(Union{Nothing, FrameReader})
    end

    @testset "a component of any other module fails, one kind at a time" begin
        @test !cannot_read(audited(args; effectors=(SM.InverseSquaredJ2GravityModel(), FrameReader())))
        @test !cannot_read(audited(args; controls=(UserControl(),)))
        @test !cannot_read(audited(args; density=UserDensity()))
        @test !cannot_read(audited(args; thermal=UserThermal()))
        @test !cannot_read(audited(args; ephemerides=UserEphemerides()))
        @test !cannot_read(audited(args; contacts=(UserContact(),)))

        links = SM.InterlinkModel()
        push!(links.graph.edge_properties, UserLink())
        @test !cannot_read(audited(args; interlinks=links))

        actuated = configuration()
        push!(actuated.dynamics_model.spacecraft[1].links[1].custom_actuators, UserActuator())
        @test !cannot_read(audited(actuated))
        sourced = configuration()
        push!(sourced.dynamics_model.spacecraft[1].links[1].data_sources, UserSource())
        @test !cannot_read(audited(sourced))

        scheduled = [(; links=[], attachments=[(; rest_schedule=(out, t) -> nothing)])]
        @test !cannot_read(audited(args; spacecraft=scheduled))
        unscheduled = [(; links=[], attachments=[(; rest_schedule=nothing)])]
        @test cannot_read(audited(args; spacecraft=unscheduled))
    end
end

end # module ReusedDerivativeTests
