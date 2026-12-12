# One-shot check that moving the benchmark's static baselines from profiles to a
# forced plan changed nothing a run can observe. Run it once, by hand:
#   julia --project -t4 test/gates/ci_ppc_forced_plan_parity_gate.jl
#
# For each static mode, with its profile still in the tree, run the same short
# constellation twice: (old) the profile's environment plus the harness's
# SPACEAGORA_RHS_CALIBRATE=off, and (new) the harness's explicit environment
# under the mode's forced plan. Both must select the same RHS plan, run the same
# policy route, and end in the same state bits.
using Test
using SpaceAGORA
using SpaceAGORA.SimulationModel

const REPO_ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const PP = SpaceAGORA.ParallelProfiles
const POL = SpaceAGORA.SimulationModel.ParallelPolicy

module PPCModes
using SpaceAGORA
struct PPCConfig
    process_workers::Int
    solver_mode::String
end
include(joinpath(Main.REPO_ROOT, "benchmarks", "studies", "parallelization_performance", "modes.jl"))
end

const CHECKED = ["outer_threads" => "R1_a", "outer_process" => "R1_b",
                 "inner_only" => "R2", "outer_inner_static" => "R3"]

function gate_config(n_sats::Int)
    planet = Earth()
    spacecraft = map(1:n_sats) do k
        root = Link(root = true, m = 500.0, ref_area = 12.0)
        ic = InitialCondition(ra = planet.Rp_e + 550_000.0 + 1_000.0 * k,
                              rp = planet.Rp_e + 550_000.0 + 1_000.0 * k,
                              i = 53.0, ω = 0.0, Ω = 10.0 * k, ν = 0.0)
        SpacecraftModel(Joint[], [root], root, true, 500.0, 0.0, root.inertia, 0, 0, ic, k)
    end
    return SimulationConfiguration(
        simulation_settings = SimulationSettings(results = false, verbose = false,
            generate_plots = false, normalize = false, save_csv = false,
            results_directory = mktempdir()),
        mission_configuration = MissionConfiguration(mission_type = MissionTime, keplerian = true,
            number_of_orbits = 1, mission_time = 20.0, orientation_sim = false,
            num_steps_to_save = 20, data_rate = 5.0),
        environment_model = EnvironmentModel(planet = planet, EI = 300.0,
            density_model = NoAtmosphereModel(),
            thermal_model = MaxwellianHeat(thermal_accomodation_factor = 1.0, planet = planet),
            topography = false, wind = false, ephemerides_model = SimpleEphemeridesModel()),
        dynamics_model = DynamicsModel(spacecraft, (InverseSquaredGravityModel(),)),
        guidance_model = GuidanceModel(guidance_effectors = (), guidance_rates = Float64[]),
        navigation_model = NavigationModel(navigation_effectors = (), navigation_rates = Float64[]),
        control_model = ControlModel(control_effectors = (), control_rates = Float64[]),
        initial_time = InitialTime(year = 2020, month = 1, day = 1, hour = 0, minute = 0, second = 0.0),
        integration_tolerances = IntegrationTolerances(reltol_orbit = 1e-9, abstol_orbit = 1e-9, dt_max_orbit = 2.0),
    )
end

# What a run selected and where it ended. The executed RHS plan is read from the
# solve's plan decision on the first step, with the solve's own parameters.
function observe(n_sats::Int)
    plans = Any[]
    probe = SpaceAGORA.SimulationEngine.DiffEqBase.DiscreteCallback(
        (u, t, integrator) -> isempty(plans),
        integrator -> begin
            p = integrator.p
            push!(plans, SpaceAGORA.SimulationEngine._rhs_execution_plan(
                p.args, p, p.args.dynamics_model.dynamic_effectors,
                length(p.args.dynamics_model.spacecraft)))
        end;
        save_positions = (false, false))
    POL.with_policy_context() do
        sol = run_simulation(gate_config(n_sats); return_solution = true, extra_callbacks = (probe,))
        t = POL.policy_telemetry_snapshot()
        plan = only(plans)
        return (rhs_plan = string(plan), trial = SpaceAGORA.SimulationEngine._rhs_calibration_mode(),
                outer = POL.outer_parallel_active(), last_mode = t.last_mode,
                last_allotment = t.last_allotment, state_hash = hash((sol.t, sol.u)))
    end
end

withenv("SPACEAGORA_RHS_CALIBRATION_PATH" => joinpath(mktempdir(), "rhs.toml"),
        "SPACEAGORA_PARALLEL_POLICY_STATE_PATH" => joinpath(mktempdir(), "state.toml")) do
    cfg = PPCModes.PPCConfig(1, "tsit5")
    @testset "forced plan reproduces profile $(profile) for $(name)" for (name, profile) in CHECKED
        mode = PPCModes.ppc_mode_specs()[name]
        @test mode.backend in ("threads", "process", "none")
        @test PPCModes.ppc_mode_forced_plan(mode) == (trial = false,)
        for outer_tasks in (1, 4), n_sats in (4, 64)
            env = PPCModes.ppc_mode_env_pairs(mode, cfg; outer_tasks = outer_tasks)
            old_env = vcat(PP.profile_env_pairs(profile; preserve_existing = false),
                           env, ["SPACEAGORA_RHS_CALIBRATE" => "off"])
            old = withenv(() -> observe(n_sats), old_env...)
            new = PP.with_forced_plan(() -> withenv(() -> observe(n_sats), env...); trial = false)
            @test new == old
            println(name, " ", profile, " outer_tasks=", outer_tasks, " sats=", n_sats, " ",
                    old.rhs_plan, " trial=", old.trial, " ",
                    new == old ? "same" : "DIFFERENT")
        end
    end
end
println("ppc_forced_plan_parity_gate_ok")
