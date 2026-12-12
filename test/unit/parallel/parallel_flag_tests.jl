using Test
using SpaceAGORA
using SpaceAGORA.SimulationModel

# SolverConfig(parallel=true): the single user-facing switch for parallel
# execution. It must (1) change nothing when off, (2) run a single simulation
# and a campaign under the flag's policy, scoped to the call and never written
# to the environment, and (3) leave nested runs inside an enclosing outer split
# alone.

const PF_SM = SpaceAGORA.SimulationModel
const PF_SE = SpaceAGORA.SimulationEngine
const PF_SC = SpaceAGORA.SimulationCampaigns
const PF_PR = SpaceAGORA.ParallelProfiles
const PF_POL = SpaceAGORA.SimulationModel.ParallelPolicy
const PF_DiscreteCallback = SpaceAGORA.SimulationEngine.DiffEqBase.DiscreteCallback

# Every variable a parallel profile used to write, plus the outer-split budget:
# the flag must leave all of them alone.
const PF_WATCHED_KEYS = sort!([
    "SPACEAGORA_PARALLEL_PROFILE", "SPACEAGORA_PERF_PARALLEL_BACKEND",
    "SPACEAGORA_OUTER_PARALLEL_ACTIVE", "SPACEAGORA_PARALLEL_POLICY_ADAPTIVE",
    "SPACEAGORA_DENSITY_CALLBACK_PARALLEL", "SPACEAGORA_CONTROL_CALLBACK_PARALLEL",
    "SPACEAGORA_THERMAL_CALLBACK_PARALLEL", "SPACEAGORA_MULTIBODY_PARALLEL",
    "SPACEAGORA_EFFECTOR_PARALLEL", "SPACEAGORA_RHS_BATCH_PARALLEL",
    "SPACEAGORA_PARALLEL_POLICY_INNER_SCHEDULER", "SPACEAGORA_PARALLEL_POLICY_V2",
    "SPACEAGORA_INNER_THREAD_BUDGET",
])

pf_env_snapshot() = Dict(k => get(ENV, k, nothing) for k in PF_WATCHED_KEYS)

# What the policy layer resolves for the calling task: the settings the flag pins.
pf_policy_view() = (
    v2 = PF_POL.policy_v2_enabled(),
    adaptive = PF_POL.adaptive_policy_enabled(),
    outer = PF_POL.outer_parallel_active(),
    scheduler = PF_POL.inner_scheduler_mode(),
    modes = Tuple(PF_POL.policy_mode_env(name) for name in (
        "SPACEAGORA_EFFECTOR_PARALLEL", "SPACEAGORA_RHS_BATCH_PARALLEL",
        "SPACEAGORA_DENSITY_CALLBACK_PARALLEL", "SPACEAGORA_CONTROL_CALLBACK_PARALLEL",
        "SPACEAGORA_MULTIBODY_PARALLEL")),
    forces_serial = PF_SE._profile_forces_serial_rhs(),
)
const PF_FLAG_VIEW = (v2 = true, adaptive = true, outer = false, scheduler = :static,
                      modes = ntuple(_ -> :auto, 5), forces_serial = false)

function pf_config(; solver_config = nothing, n_sats::Int = 1, mission_s::Float64 = 30.0)
    planet = PF_SM.Earth()
    spacecraft = map(1:n_sats) do k
        root = Link(root = true, m = 500.0, ref_area = 12.0)
        ic = InitialCondition(ra = planet.Rp_e + 550_000.0 + 1_000.0 * k,
                              rp = planet.Rp_e + 550_000.0 + 1_000.0 * k,
                              i = 53.0, ω = 0.0, Ω = 10.0 * k, ν = 0.0)
        SpacecraftModel(Joint[], [root], root, true, 500.0, 0.0, root.inertia, 0, 0, ic, k)
    end
    return SimulationConfiguration(
        simulation_settings = SimulationSettings(
            results = false, verbose = false, generate_plots = false, normalize = false,
            save_csv = false, results_directory = mktempdir(),
        ),
        mission_configuration = MissionConfiguration(
            mission_type = MissionTime, keplerian = true, number_of_orbits = 1,
            mission_time = mission_s, orientation_sim = false, num_steps_to_save = 20,
            data_rate = 5.0,
        ),
        environment_model = EnvironmentModel(
            planet = planet, EI = 300.0,
            density_model = NoAtmosphereModel(),
            thermal_model = MaxwellianHeat(thermal_accomodation_factor = 1.0, planet = planet),
            topography = false, wind = false,
            ephemerides_model = SimpleEphemeridesModel(),
        ),
        dynamics_model = DynamicsModel(spacecraft, (InverseSquaredGravityModel(),)),
        guidance_model = GuidanceModel(guidance_effectors = (), guidance_rates = Float64[]),
        navigation_model = NavigationModel(navigation_effectors = (), navigation_rates = Float64[]),
        control_model = ControlModel(control_effectors = (), control_rates = Float64[]),
        initial_time = InitialTime(year = 2020, month = 1, day = 1, hour = 0, minute = 0, second = 0.0),
        integration_tolerances = IntegrationTolerances(reltol_orbit = 1e-9, abstol_orbit = 1e-9, dt_max_orbit = 2.0),
        solver_config = solver_config,
    )
end

# A callback that records the policy the solve actually ran under, on its
# first step. `sink` collects one view per solve (a campaign has several).
function pf_env_probe(sink::Vector, lock_ = ReentrantLock())
    seen = Ref(false)
    condition = (u, t, integrator) -> !seen[]
    affect! = integrator -> begin
        seen[] = true
        lock(lock_) do
            push!(sink, pf_policy_view())
        end
        return nothing
    end
    return PF_DiscreteCallback(condition, affect!; save_positions = (false, false))
end

pf_throwing_probe() = PF_DiscreteCallback((u, t, i) -> true,
                                          i -> error("parallel flag probe failure");
                                          save_positions = (false, false))

# Every test below runs against a scratch directory, so the real store
# under output/parallel_policy_state is never read or written.
const PF_TMP = mktempdir()

# The flag turns on persisted policy state (hints, RHS calibration); point all
# of it at the scratch directory too.
const PF_ISOLATION = [
    "SPACEAGORA_PARALLEL_POLICY_STATE_PATH" => joinpath(PF_TMP, "policy_state.toml"),
    "SPACEAGORA_RHS_CALIBRATION_PATH" => joinpath(PF_TMP, "rhs_calibration.toml"),
]

withenv(PF_ISOLATION...) do

@testset "SolverConfig carries the flag, off by default" begin
    @test PF_SM.SolverConfig().parallel === false
    @test PF_SM.SolverConfig(parallel = true).parallel === true
    @test SpaceAGORA.SolverConfig === PF_SM.SolverConfig
    @test !PF_PR.flag_policy_active()
end

@testset "parallel=false is the default path: same policy, bit-identical trajectory" begin
    let
        before = pf_policy_view()
        seen_nothing = Any[]
        seen_false = Any[]
        sol_nothing = run_simulation(pf_config(); return_solution = true,
                                     extra_callbacks = (pf_env_probe(seen_nothing),))
        sol_false = run_simulation(pf_config(solver_config = PF_SM.SolverConfig(parallel = false));
                                   return_solution = true,
                                   extra_callbacks = (pf_env_probe(seen_false),))
        @test sol_nothing.t == sol_false.t
        @test sol_nothing.u == sol_false.u
        @test only(seen_nothing) == only(seen_false) == before
        @test before != PF_FLAG_VIEW
    end
end

@testset "parallel=true runs one simulation under the flag's policy without touching ENV" begin
    # Stale shell values the flag must override for the run.
    withenv("SPACEAGORA_PARALLEL_POLICY_V2" => "0",
            "SPACEAGORA_PARALLEL_POLICY_INNER_SCHEDULER" => "dynamic",
            "SPACEAGORA_EFFECTOR_PARALLEL" => "off",
            "SPACEAGORA_PARALLEL_PROFILE" => "R0",
            "SPACEAGORA_OUTER_PARALLEL_ACTIVE" => nothing) do
        before = pf_env_snapshot()
        seen = Any[]
        sol_off = run_simulation(pf_config(); return_solution = true)
        sol_on = run_simulation(pf_config(solver_config = PF_SM.SolverConfig(parallel = true));
                                return_solution = true, extra_callbacks = (pf_env_probe(seen),))
        @test only(seen) == PF_FLAG_VIEW
        @test pf_policy_view() != PF_FLAG_VIEW
        @test pf_env_snapshot() == before
        # Same physics; the flag changes scheduling only (a one-satellite,
        # vacuum run threads nothing, so the answer is the same bits).
        @test sol_on.u[end] ≈ sol_off.u[end] rtol = 1e-9

        # An exception inside the run leaves no policy behind.
        @test_throws Exception run_simulation(
            pf_config(solver_config = PF_SM.SolverConfig(parallel = true));
            extra_callbacks = (pf_throwing_probe(),))
        @test !PF_PR.flag_policy_active()
        @test_throws ErrorException PF_SE._with_parallel_flag(true) do
            @test pf_policy_view() == PF_FLAG_VIEW
            error("inside the flag scope")
        end
        @test !PF_PR.flag_policy_active()
        @test pf_env_snapshot() == before
    end
end

@testset "parallel=true through a SimulationEngineConfig" begin
    withenv("SPACEAGORA_PARALLEL_POLICY_V2" => nothing) do
        before = pf_env_snapshot()
        engine_on = PF_SE.SimulationEngineConfig(solver = PF_SM.SolverConfig(parallel = true))

        seen = Any[]
        run_simulation(engine_on, pf_config(); extra_callbacks = (pf_env_probe(seen),))
        @test only(seen) == PF_FLAG_VIEW
        @test pf_env_snapshot() == before

        # An explicit args.solver_config wins over the engine config, as it does
        # for every other solver field.
        seen_off = Any[]
        run_simulation(engine_on, pf_config(solver_config = PF_SM.SolverConfig(parallel = false));
                       extra_callbacks = (pf_env_probe(seen_off),))
        @test !only(seen_off).v2
        seen_on = Any[]
        run_simulation(PF_SE.SimulationEngineConfig(),
                       pf_config(solver_config = PF_SM.SolverConfig(parallel = true));
                       extra_callbacks = (pf_env_probe(seen_on),))
        @test only(seen_on) == PF_FLAG_VIEW
        @test pf_env_snapshot() == before

        # The flag and a different explicit profile contradict each other.
        conflicting = PF_SE.SimulationEngineConfig(parallel = PF_SE.ParallelConfig(profile = "R2"),
                                                   solver = PF_SM.SolverConfig(parallel = true))
        @test_throws ArgumentError run_simulation(conflicting, pf_config())
        @test pf_env_snapshot() == before
    end
end

@testset "a nested parallel run keeps the enclosing split's settings" begin
    withenv("SPACEAGORA_OUTER_PARALLEL_ACTIVE" => "1",
            "SPACEAGORA_INNER_THREAD_BUDGET" => "2",
            "SPACEAGORA_PARALLEL_POLICY_V2" => nothing) do
        before = pf_policy_view()
        seen = Any[]
        run_simulation(pf_config(solver_config = PF_SM.SolverConfig(parallel = true));
                       extra_callbacks = (pf_env_probe(seen),))
        @test only(seen) == before
        @test before.outer && !before.v2
        @test !PF_SE._parallel_flag_applies(true)
        # The same holds inside a campaign's own split.
        PF_PR.with_outer_split(1) do
            @test !PF_SE._parallel_flag_applies(true)
        end
    end
end

@testset "ParallelConfig(profile=...) expands the whole profile" begin
    cfg_r7 = PF_SE.SimulationEngineConfig(parallel = PF_SE.ParallelConfig(profile = "R7"))
    overrides = PF_SE._engine_env_overrides(cfg_r7)
    for (k, v) in PF_PR.profile_env_pairs(PF_PR.R7; preserve_existing = false)
        @test overrides[k] == v
    end
    @test overrides["SPACEAGORA_PARALLEL_POLICY_ADAPTIVE"] == "1"

    # An explicit non-default field still overrides its profile value.
    cfg_override = PF_SE.SimulationEngineConfig(parallel = PF_SE.ParallelConfig(
        profile = "R7", density_callback_parallel_mode = "off", outer_parallel_active = true))
    overrides = PF_SE._engine_env_overrides(cfg_override)
    @test overrides["SPACEAGORA_DENSITY_CALLBACK_PARALLEL"] == "off"
    @test overrides["SPACEAGORA_OUTER_PARALLEL_ACTIVE"] == "1"
    @test overrides["SPACEAGORA_CONTROL_CALLBACK_PARALLEL"] == PF_PR.profile_config(PF_PR.R7).control_mode
    @test overrides["SPACEAGORA_PARALLEL_POLICY_V2"] == "1"

    # No profile: exactly the fixed set it always wrote.
    overrides = PF_SE._engine_env_overrides(PF_SE.SimulationEngineConfig())
    @test !haskey(overrides, "SPACEAGORA_PARALLEL_PROFILE")
    @test !haskey(overrides, "SPACEAGORA_PARALLEL_POLICY_V2")
    @test overrides["SPACEAGORA_OUTER_PARALLEL_ACTIVE"] == "0"
    @test overrides["SPACEAGORA_PARALLEL_POLICY_ADAPTIVE"] == "0"
    for key in ("SPACEAGORA_EFFECTOR_PARALLEL", "SPACEAGORA_RHS_BATCH_PARALLEL",
                "SPACEAGORA_DENSITY_CALLBACK_PARALLEL", "SPACEAGORA_CONTROL_CALLBACK_PARALLEL",
                "SPACEAGORA_THERMAL_CALLBACK_PARALLEL")
        @test overrides[key] == "auto"
    end

    # An unknown profile is an error rather than a silently ignored string.
    @test_throws ArgumentError PF_SE._engine_env_overrides(
        PF_SE.SimulationEngineConfig(parallel = PF_SE.ParallelConfig(profile = "R9")))
end

@testset "campaigns take the flag" begin
    no_pool = PF_PR.OuterRouteTuning(process_max_workers = 1)
    withenv("SPACEAGORA_PARALLEL_POLICY_V2" => nothing,
            "SPACEAGORA_OUTER_PARALLEL_ACTIVE" => nothing,
            # Keep the campaign's route state out of the persisted store.
            "SPACEAGORA_PARALLEL_POLICY_STATE_PERSIST" => "0") do
        before = pf_env_snapshot()

        # run_monte_carlo: the keyword.
        result = run_monte_carlo(1:3; parallel = true, route_tuning = no_pool) do seed
            (seed, PF_POL.policy_v2_enabled(), PF_POL.adaptive_policy_enabled())
        end
        @test length(result.successful) == 3
        @test all(s -> s.value[2] && s.value[3], result.successful)
        @test pf_env_snapshot() == before
        # Without it, nothing changes: serial, no flag environment.
        result = run_monte_carlo(1:2) do seed
            PF_POL.policy_v2_enabled()
        end
        @test result.threads == 1
        @test all(s -> s.value === false, result.successful)
        @test_throws ArgumentError run_monte_carlo(identity, 1:2; parallel = true, threads = 2)
        @test_throws ArgumentError run_monte_carlo(identity, 1:2; parallel = true, threads = 1)
        @test run_monte_carlo(identity, 1:2; threads = 1).threads == 1

        # run_constellation_ensemble: inferred from the members' configuration.
        args_on = pf_config(solver_config = PF_SM.SolverConfig(parallel = true), n_sats = 2)
        seen = Any[]
        probe = pf_env_probe(seen)
        result = run_constellation_ensemble(args_on; route_tuning = no_pool,
                                            extra_callbacks = (probe,))
        @test length(result.successful) == 2
        @test !isempty(seen)
        @test all(s -> s.v2 && s.adaptive, seen)
        @test pf_env_snapshot() == before
        @test_throws ArgumentError run_constellation_ensemble(args_on; threads = 2)

        args_off = pf_config(n_sats = 2)
        seen_off = Any[]
        result = run_constellation_ensemble(args_off; extra_callbacks = (pf_env_probe(seen_off),))
        @test result.threads == 1
        @test all(s -> !s.v2, seen_off)

        # Members that disagree are an error.
        @test PF_SC._campaign_parallel_flag([args_on, args_on]) === true
        @test PF_SC._campaign_parallel_flag([args_off, pf_config(solver_config = PF_SM.SolverConfig())]) === false
        @test_throws ArgumentError PF_SC._campaign_parallel_flag([args_on, args_off])
    end
end

@testset "the profile machinery is internal, not exported" begin
    exported = Set(names(SpaceAGORA))
    for sym in (:ParallelProfile, :ParallelProfileConfig, :parse_parallel_profile,
                :parallel_profile_name, :profile_config, :profile_env_pairs, :with_parallel_profile,
                :OuterRouteFeatures, :OuterRouteTuning,
                :campaign_route_features)
        @test !(sym in exported)
    end
    @test isdefined(SpaceAGORA.ParallelProfiles, :with_parallel_profile)
    @test :SolverConfig in exported
end

end # withenv(PF_ISOLATION...)
