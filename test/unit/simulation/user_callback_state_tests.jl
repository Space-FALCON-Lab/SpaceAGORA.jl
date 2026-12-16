module UserCallbackStateTests
# A run with the user's own callbacks hands the solver the plain vector, as a
# run without them does, and the callbacks read it by name through
# `state_view`: adding a callback that changes nothing leaves the trajectory
# bit for bit the same. (A solver holding the named ComponentVector rounds
# differently on some CPUs, such as AMD EPYC 9V74, and under code coverage.)
using Test
using SpaceAGORA
using SpaceAGORA.SimulationModel
using OrdinaryDiffEq: DiscreteCallback
import SpaceAGORA.TelemetryVerification: make_example_config, make_three_body_spacecraft

const SM = SpaceAGORA.SimulationModel

function config()
    spacecraft(index) = make_three_body_spacecraft(bus_dims=(1.0, 1.0, 1.0), panel_dims=(0.01, 1.0, 0.5),
        bus_mass=200.0, panel_mass_each=5.0, panel_offset_y=1.0,
        ic=InitialCondition(ra=7.0e6, rp=7.0e6, i=53.0, ω=0.0, Ω=0.0, ν=30.0 * index), prop_mass=0.0, id=index)
    base = make_example_config(planet=make_no_gram_planet(:earth), spacecraft=spacecraft(1), mission_time=500.0,
        initial_time=InitialTime(year=2020, month=1, day=1, hour=0, minute=0, second=0.0),
        dynamic_effectors=(SM.InverseSquaredJ2GravityModel(),), density_model=SM.NoAtmosphereModel(),
        ephemerides_model=SM.SimpleEphemeridesModel(), orientation_sim=false, keplerian=true, EI_km=120.0,
        verbose=false, results=false, solver_config=SM.SolverConfig(solver_mode=:tsit5))
    return SM.SimConfig._with_configuration(base;
        dynamics_model=SM.DynamicsModel([spacecraft(k) for k in 1:3], base.dynamics_model.dynamic_effectors))
end

@testset "user callbacks read the state by name and leave the trajectory unchanged" begin
    plain = run_simulation(config(); return_solution=true)
    seen = Float64[]
    observer = DiscreteCallback((u, t, integrator) -> true,
        integrator -> push!(seen, state_view(integrator).sc[2].pos[1]); save_positions=(false, false))
    observed = run_simulation(config(); return_solution=true, extra_callbacks=(observer,))
    @test !isempty(seen)
    @test seen[end] == observed.u[end].sc[2].pos[1]
    @test observed.t == plain.t
    @test observed.u == plain.u
end

end
