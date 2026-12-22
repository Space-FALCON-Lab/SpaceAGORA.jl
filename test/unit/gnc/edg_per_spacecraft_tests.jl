# The energy-depletion guidance and control declared on each spacecraft: the bind
# and scope contract, the bits of a run against the same pair at configuration
# level, and the split of `run_constellation_ensemble(split=:auto)`.
module EDGPerSpacecraftTests
using Test, LinearAlgebra, StaticArrays, SpaceAGORA
const SM = SpaceAGORA.SimulationModel
const SC = SpaceAGORA.SimulationCampaigns
const PLANET = SM.make_no_gram_planet(:earth)

const EDG = SM.AerobrakingEnergyDepletionConfig(guidance_modes=(:max_energy_depletion,),
    max_energy_submodes=(:heat_rate, :structural_load), controlled_panel_links=(2, 3), heat_rate_limit_w_cm2=0.05,
    structural_load_limit_pa=0.5, min_alpha_rad=1e-4, max_alpha_rad=pi / 2)

# Spacecraft at different altitudes and phases inside the atmosphere, so each gets
# its own command. `declared` puts the guidance and control pair on each spacecraft
# instead of the configuration; either way one state is built for the run.
function configuration(n; declared::Bool, mission_time=30.0)
    state = SM.AerobrakingEnergyDepletionState(num_sats=n)
    guidance = SM.AerobrakingEnergyDepletionGuidanceModel(EDG, state)
    control = SM.AerobrakingEnergyDepletionControlModel(EDG, state)
    sats = map(1:n) do id
        altitude = 105e3 + 4e3 * id
        sc = SM.make_three_body_spacecraft(bus_dims=(2.0, 2.0, 2.0), panel_dims=(0.02, 2.0, 1.0), bus_mass=500.0,
            panel_mass_each=10.0, panel_offset_y=2.0, id=id,
            ic=SM.InitialCondition(ra=PLANET.Rp_e + altitude, rp=PLANET.Rp_e + altitude, i=0.0, ω=0.0, Ω=0.0, ν=10.0id))
        declared ? SM.SimConfig._with_fields(sc; guidance=SM.GuidanceModel((guidance,), [1 / 3]),
            control=SM.ControlModel((control,), [1 / 3])) : sc
    end
    return SM.SimulationConfiguration(
        simulation_settings=SM.SimulationSettings(results=false, verbose=false, generate_plots=false),
        mission_configuration=SM.MissionConfiguration(mission_type=SM.MissionTime, mission_time=mission_time, keplerian=false,
            orientation_sim=false, num_steps_to_save=25),
        environment_model=SM.EnvironmentModel(planet=PLANET, EI=160.0,
            density_model=SM.ExponentialAtmosphereModel(1e-8, 120e3, 20e3; temperature_k=200.0),
            ephemerides_model=SM.SimpleEphemeridesModel(), wind=false, topography=false,
            thermal_model=SM.MaxwellianHeat(thermal_accomodation_factor=1.0, planet=PLANET)),
        dynamics_model=SM.DynamicsModel(SM.SpacecraftModel[sats...], (SM.InverseSquaredGravityModel(), SM.AerodynamicCoefficientfM())),
        guidance_model=declared ? SM.GuidanceModel((), Float64[]) : SM.GuidanceModel((guidance,), [1 / 3]),
        control_model=declared ? SM.ControlModel((), Float64[]) : SM.ControlModel((control,), [1 / 3]),
        initial_time=SM.InitialTime(year=2024, month=1, day=1), solver_config=SM.SolverConfig(solver_mode=:tsit5))
end

@testset "bind and scope" begin
    state = SM.AerobrakingEnergyDepletionState(num_sats=3)
    g = SM.AerobrakingEnergyDepletionGuidanceModel(EDG, state)
    c = SM.AerobrakingEnergyDepletionControlModel(EDG, state)
    @test spacecraft_scope(g) isa AllSpacecraft
    @test spacecraft_scope(c) isa AllSpacecraft
    for model in (g, c)
        bound = bind_spacecraft(model, 2)
        @test spacecraft_scope(bound) == BoundSpacecraft((2,))
        @test bound.state === state && bound.config === EDG
        @test bind_spacecraft(bound, 2) === bound
        @test spacecraft_scope(bind_spacecraft(bound, 3)) == BoundSpacecraft((3,))
        @test_throws ArgumentError bind_spacecraft(model, 0)
        @test_throws ArgumentError bind_spacecraft(model, 4)
    end
    @test bind_spacecraft(c, 1).aoa_effector === c.aoa_effector
    @test held_command(bind_spacecraft(c, 2), 1) === nothing
    @test held_command(c, 1) !== nothing
end

@testset "per-spacecraft declaration gives the bits of the configuration-level pair" begin
    solve(declared) = run_simulation(configuration(3; declared); return_solution=true)
    shared, each = solve(false), solve(true)
    # Every GNC tick callback saves the state before and after it fires, so three
    # bound copies save the same instants more often than one model does; the
    # trajectory is compared at each saved instant, by the last state saved there.
    last_state(sol) = Dict(zip(sol.t, sol.u))
    @test unique(shared.t) == unique(each.t)
    @test last_state(shared) == last_state(each)
    @test shared.u[end] == each.u[end]
end

@testset "split" begin
    args = configuration(4; declared=true)
    # Every spacecraft reaches the atmosphere, so each gets its own solve.
    groups, reason = SC._auto_split_groups(args)
    @test groups == [[1], [2], [3], [4]]
    whole = run_constellation_ensemble(args; split=:never, merge_results=true, return_results=true)
    separate = run_constellation_ensemble(args; split=:auto, merge_results=true, return_results=true)
    @test length(whole.campaign.samples) == 1 && length(separate.campaign.samples) == 4
    @test separate.constellation.success == fill(true, 4)
    final(result, k) = (rows = result.members[result.members.spacecraft .== k, :];
                        SVector(rows.pos_1[end], rows.pos_2[end], rows.pos_3[end]))
    # The shared solve takes one step for all spacecraft, the split one per spacecraft,
    # so the end states differ by integration error; a wrong spacecraft mapping would
    # differ by the spacecraft's separation (kilometers).
    tolerance = 1.0e-2
    @test maximum(norm(final(whole, k) - final(separate, k)) for k in 1:4) < tolerance
    @test minimum(norm(final(whole, j) - final(whole, k)) for j in 1:4 for k in (j + 1):4) > 1000 * tolerance
end
end
