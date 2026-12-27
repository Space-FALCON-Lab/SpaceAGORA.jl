using Test
using SpaceAGORA
using SpaceAGORA.SimulationModel

# Parallel execution is the default: a run needs no flag and no variable to be
# under the policy, the policy's decisions are scoped to the call and never
# written to the environment, and a run nested in an enclosing outer split keeps
# the split's settings.

const PF_SM = SpaceAGORA.SimulationModel
const PF_SE = SpaceAGORA.SimulationEngine
const PF_SC = SpaceAGORA.SimulationCampaigns
const PF_PR = SpaceAGORA.ParallelProfiles
const PF_POL = SpaceAGORA.SimulationModel.ParallelPolicy
const PF_DiscreteCallback = SpaceAGORA.SimulationEngine.DiffEqBase.DiscreteCallback

# Every variable a parallel profile used to write, plus the outer-split budget:
# the policy must leave all of them alone.
const PF_WATCHED_KEYS = sort!([
    "SPACEAGORA_PARALLEL_PROFILE", "SPACEAGORA_OUTER_PARALLEL_ACTIVE",
    "SPACEAGORA_PARALLEL_POLICY_ADAPTIVE", "SPACEAGORA_DENSITY_CALLBACK_PARALLEL",
    "SPACEAGORA_CONTROL_CALLBACK_PARALLEL", "SPACEAGORA_THERMAL_CALLBACK_PARALLEL",
    "SPACEAGORA_MULTIBODY_PARALLEL", "SPACEAGORA_EFFECTOR_PARALLEL",
    "SPACEAGORA_RHS_BATCH_PARALLEL", "SPACEAGORA_PARALLEL_POLICY_INNER_SCHEDULER",
    "SPACEAGORA_PARALLEL_POLICY_V2", "SPACEAGORA_INNER_THREAD_BUDGET",
])

pf_env_snapshot() = Dict(k => get(ENV, k, nothing) for k in PF_WATCHED_KEYS)

# What the policy layer resolves for the calling task.
pf_policy_view() = (
    v2 = PF_POL.policy_v2_enabled(),
    adaptive = PF_POL.adaptive_policy_enabled(),
    outer = PF_POL.outer_parallel_active(),
    scheduler = PF_POL.inner_scheduler_mode(),
    modes = Tuple(PF_POL.policy_mode(s) for s in (:effector, :rhs_batch, :density, :control, :multibody)),
)
const PF_DEFAULT_VIEW = (v2 = true, adaptive = true, outer = false, scheduler = :static,
                         modes = ntuple(_ -> :auto, 5))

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

# Every test below runs against a scratch directory, so the real calibration
# store under output/ is never read or written.
const PF_TMP = mktempdir()

withenv("SPACEAGORA_RHS_CALIBRATION_PATH" => joinpath(PF_TMP, "rhs_calibration.toml")) do

@testset "SolverConfig has no parallel setting" begin
    @test !(:parallel in fieldnames(PF_SM.SolverConfig))
    @test SpaceAGORA.SolverConfig === PF_SM.SolverConfig
end

@testset "a plain run is under the policy, whatever the shell exported" begin
    # Stale values from the old profiles, set in the shell, change nothing.
    withenv("SPACEAGORA_PARALLEL_PROFILE" => "R0", "SPACEAGORA_PARALLEL_POLICY_ADAPTIVE" => "0",
            "SPACEAGORA_PARALLEL_POLICY_V2" => "0", "SPACEAGORA_EFFECTOR_PARALLEL" => "off",
            "SPACEAGORA_OUTER_PARALLEL_ACTIVE" => "1") do
        seen = Any[]
        run_simulation(pf_config(); extra_callbacks = (pf_env_probe(seen),))
        @test only(seen) == PF_DEFAULT_VIEW
        @test pf_policy_view() == PF_DEFAULT_VIEW
    end
end

@testset "a plain run and an exactly serial run agree, and the ENV is untouched" begin
    before = pf_env_snapshot()
    seen = Any[]
    sol = run_simulation(pf_config(); return_solution = true, extra_callbacks = (pf_env_probe(seen),))
    sol_serial = SpaceAGORA.ParallelProfiles.with_forced_plan(; SpaceAGORA.ParallelProfiles.serial_plan()...) do
        run_simulation(pf_config(); return_solution = true)
    end
    @test only(seen) == PF_DEFAULT_VIEW
    @test pf_env_snapshot() == before
    # A one-satellite vacuum run threads nothing, so the answer is the same bits.
    @test sol.u[end] ≈ sol_serial.u[end] rtol = 1e-9

    # An exception inside the run leaves no policy behind.
    @test_throws Exception run_simulation(pf_config(); extra_callbacks = (pf_throwing_probe(),))
    @test pf_policy_view() == PF_DEFAULT_VIEW
    @test pf_env_snapshot() == before
end

@testset "a run through a SimulationEngineConfig is under the policy too" begin
    before = pf_env_snapshot()
    seen = Any[]
    run_simulation(PF_SE.SimulationEngineConfig(), pf_config(); extra_callbacks = (pf_env_probe(seen),))
    @test only(seen) == PF_DEFAULT_VIEW
    @test pf_env_snapshot() == before
end

@testset "a nested run keeps the enclosing split's settings" begin
    PF_PR.with_outer_split(2) do
        seen = Any[]
        run_simulation(pf_config(); extra_callbacks = (pf_env_probe(seen),))
        @test only(seen).outer
        @test PF_POL.effective_inner_thread_budget() == min(2, Threads.nthreads())
    end
end

@testset "campaigns are under the policy" begin
    no_pool = PF_PR.OuterRouteTuning(process_max_workers = 1)
    before = pf_env_snapshot()

    result = run_monte_carlo(1:3; route_tuning = no_pool) do seed
        (seed, PF_POL.policy_v2_enabled(), PF_POL.adaptive_policy_enabled())
    end
    @test length(result.successful) == 3
    @test all(s -> s.value[2] && s.value[3], result.successful)
    @test pf_env_snapshot() == before

    args = pf_config(n_sats = 2)
    seen = Any[]
    result = run_constellation_ensemble(args; route_tuning = no_pool,
                                        extra_callbacks = (pf_env_probe(seen),))
    @test length(result.successful) == 2
    @test !isempty(seen)
    @test all(s -> s.v2 && s.adaptive, seen)
    @test pf_env_snapshot() == before

    # A fixed worker count is still available through the spec.
    fixed = run_monte_carlo(identity, MonteCarloSpec(seeds = 1:2, threads = 1))
    @test fixed.threads == 1
end

@testset "an ensemble solve of one spacecraft runs on one inner thread" begin
    budget_in(config) = PF_SC._with_member_inner_budget(PF_POL.effective_inner_thread_budget, config)
    share = min(2, Threads.nthreads())
    PF_PR.with_outer_split(share) do
        @test budget_in(pf_config(n_sats = 1)) == 1
        @test budget_in(pf_config(n_sats = 2)) == share
        # A budget set by hand wins: by a forced plan or by the variable.
        PF_PR.with_forced_plan(rhs_width = share) do
            @test budget_in(pf_config(n_sats = 1)) == share
        end
        withenv("SPACEAGORA_INNER_THREAD_BUDGET" => "2") do
            @test budget_in(pf_config(n_sats = 1)) == share
        end
    end
end

@testset "ensemble members run on the inner budget the helper sets" begin
    # Each member's solve records the budget it sees, so removing the helper from
    # the member runner fails here even though the helper's own test passes.
    function member_budgets(; sats)
        seen = Int[]
        guard = ReentrantLock()
        factory = _ -> begin
            done = Ref(false)
            PF_DiscreteCallback((u, t, integrator) -> !done[],
                integrator -> begin
                    done[] = true
                    lock(() -> push!(seen, PF_POL.effective_inner_thread_budget()), guard)
                    nothing
                end; save_positions = (false, false))
        end
        result = run_constellation_ensemble(pf_config(n_sats = sats, mission_s = 5.0);
            extra_callback_factories = (factory,))
        @test length(result.successful) == sats
        return seen
    end
    if Threads.nthreads() >= 2
        @test member_budgets(sats = 2) == [1, 1]
        withenv("SPACEAGORA_INNER_THREAD_BUDGET" => "2") do
            @test all(==(2), member_budgets(sats = 2))
        end
    end
end

@testset "the routing machinery is internal, not exported" begin
    exported = Set(names(SpaceAGORA))
    for sym in (:ParallelProfile, :profile_env_pairs, :with_parallel_profile, :ParallelConfig,
                :OuterRouteFeatures, :OuterRouteTuning, :campaign_route_features)
        @test !(sym in exported)
    end
    @test !isdefined(SpaceAGORA.ParallelProfiles, :with_flag_policy)
    @test !isdefined(SpaceAGORA.ParallelProfiles, :profile_env_pairs)
    @test :SolverConfig in exported
end

end # withenv
