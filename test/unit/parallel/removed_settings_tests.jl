using Test
using Logging
using SpaceAGORA

# Parallel execution is the default, so the old ways of switching it are gone.
# A script that still uses one must keep running: each removed keyword and each
# removed environment variable is named in one warning per process and ignored.

const RS_PR = SpaceAGORA.ParallelProfiles
const RS_SM = SpaceAGORA.SimulationModel

# Run `f`, return the warnings it logged.
function rs_warnings(f)
    logger = Test.TestLogger(min_level = Logging.Warn)
    with_logger(f, logger)
    return [string(r.message) for r in logger.logs]
end

# Environment variables the warning covers, set to something a reader would reject.
rs_set(f, names...) = withenv(f, (n => "bogus" for n in names)...)

@testset "a removed environment variable warns once, naming it, and is ignored" begin
    RS_PR._reset_removed_warnings!()
    rs_set("SPACEAGORA_PARALLEL_PROFILE", "SPACEAGORA_PLANNER_ALLOW_MIXED",
           "SPACEAGORA_GRAM_ISOLATED_POOL_THRESHOLD", "SPACEAGORA_POLICY_REGRET_GUARD") do
        first_run = rs_warnings(RS_PR.warn_removed_env_once)
        @test length(first_run) == 1
        for name in ("SPACEAGORA_PARALLEL_PROFILE", "SPACEAGORA_PLANNER_ALLOW_MIXED",
                     "SPACEAGORA_GRAM_ISOLATED_POOL_THRESHOLD", "SPACEAGORA_POLICY_REGRET_GUARD")
            @test occursin(name, only(first_run))
        end
        @test isempty(rs_warnings(RS_PR.warn_removed_env_once))
    end
    # A variable set later is a new name, and warns on its own.
    rs_set("SPACEAGORA_PREDICTIVE_MARGIN") do
        later = rs_warnings(RS_PR.warn_removed_env_once)
        @test length(later) == 1 && occursin("SPACEAGORA_PREDICTIVE_MARGIN", only(later))
        @test !occursin("SPACEAGORA_PARALLEL_PROFILE", only(later))
    end
    # Variables that are still honored are not in the list.
    RS_PR._reset_removed_warnings!()
    withenv("SPACEAGORA_CORE_BUDGET" => "2", "SPACEAGORA_MEMORY_BUDGET_GB" => "8") do
        @test isempty(rs_warnings(RS_PR.warn_removed_env_once))
    end
end

@testset "a removed RHS calibration knob warns, naming it" begin
    RS_PR._reset_removed_warnings!()
    rs_set("SPACEAGORA_RHS_CALIBRATE_SEED_TOPK", "SPACEAGORA_RHS_LOCK_WIDTH_CAP",
           "SPACEAGORA_RHS_CALIBRATE_OVERRIDE_MARGIN", "SPACEAGORA_RHS_CALIBRATE_CONFIRM",
           "SPACEAGORA_RHS_CALIBRATE_CONFIRM_SOLVES", "SPACEAGORA_RHS_CALIBRATE_CONFIRM_MARGIN",
           "SPACEAGORA_RHS_CALIBRATE_SWEEP_NS_FLOOR", "SPACEAGORA_RHS_CALIBRATE_REVERIFY_SHARE",
           "SPACEAGORA_RHS_CALIBRATE_MIN_SOLVE_S") do
        warned = only(rs_warnings(RS_PR.warn_removed_env_once))
        @test occursin("SPACEAGORA_RHS_CALIBRATE_SEED_TOPK", warned)
        @test occursin("SPACEAGORA_RHS_LOCK_WIDTH_CAP", warned)
        @test occursin("SPACEAGORA_RHS_CALIBRATE_OVERRIDE_MARGIN", warned)
        for name in ("SPACEAGORA_RHS_CALIBRATE_CONFIRM", "SPACEAGORA_RHS_CALIBRATE_CONFIRM_SOLVES",
                     "SPACEAGORA_RHS_CALIBRATE_CONFIRM_MARGIN", "SPACEAGORA_RHS_CALIBRATE_SWEEP_NS_FLOOR",
                     "SPACEAGORA_RHS_CALIBRATE_REVERIFY_SHARE", "SPACEAGORA_RHS_CALIBRATE_MIN_SOLVE_S")
            @test occursin(name, warned)
        end
    end
end

@testset "a removed per-region width search setting warns, naming it" begin
    RS_PR._reset_removed_warnings!()
    names = ("SPACEAGORA_RHS_REGION_WIDTH", "SPACEAGORA_RHS_REGION_WIDTH_TRACE")
    rs_set(names...) do
        warned = only(rs_warnings(RS_PR.warn_removed_env_once))
        for name in names
            @test occursin(name, warned)
        end
    end
end

@testset "a removed minimum thread budget warns, naming it" begin
    RS_PR._reset_removed_warnings!()
    names = ("SPACEAGORA_AUTO_THREAD_MIN_BUDGET", "SPACEAGORA_DENSITY_CALLBACK_AUTO_THREAD_MIN_BUDGET",
             "SPACEAGORA_DENSITY_CALLBACK_LOCKFREE_AUTO_THREAD_MIN_BUDGET",
             "SPACEAGORA_THERMAL_CALLBACK_AUTO_THREAD_MIN_BUDGET", "SPACEAGORA_EFFECTOR_FLAT_MIN_THREAD_BUDGET")
    rs_set(names...) do
        warned = only(rs_warnings(RS_PR.warn_removed_env_once))
        for name in names
            @test occursin(name, warned)
        end
    end
end

@testset "a removed density callback width sweep setting warns, naming it" begin
    RS_PR._reset_removed_warnings!()
    names = ("SPACEAGORA_CALLBACK_WIDTH_CALIBRATE", "SPACEAGORA_CALLBACK_WIDTH_CALIBRATE_N_TIMED",
             "SPACEAGORA_CALLBACK_WIDTH_CALIBRATE_MIN_STEPS")
    rs_set(names...) do
        warned = only(rs_warnings(RS_PR.warn_removed_env_once))
        for name in names
            @test occursin(name, warned)
        end
    end
end

@testset "a run ignores removed variables instead of obeying or refusing them" begin
    # R0 used to force a serial RHS; "bogus" mode values used to throw.
    RS_PR._reset_removed_warnings!()
    rs_set("SPACEAGORA_PARALLEL_PROFILE", "SPACEAGORA_RHS_EXECUTION_MODE", "SPACEAGORA_EFFECTOR_PARALLEL",
           "SPACEAGORA_PARALLEL_POLICY_V2", "SPACEAGORA_OUTER_PARALLEL_ACTIVE") do
        warned = rs_warnings() do
            seen = Ref{Any}(nothing)
            result = run_monte_carlo(1:2) do seed
                (RS_SM.ParallelPolicy.policy_v2_enabled(), RS_SM.ParallelPolicy.policy_mode(:effector),
                 RS_SM.ParallelPolicy.outer_parallel_active() == (RS_PR.outer_split() !== nothing))
            end
            @test all(s -> s.success && s.value == (true, :auto, true), result.samples)
        end
        @test count(w -> occursin("SPACEAGORA_PARALLEL_PROFILE", w), warned) == 1
    end
end

@testset "SolverConfig(parallel=) is accepted, warns once and is dropped" begin
    RS_PR._reset_removed_warnings!()
    warned = rs_warnings() do
        a = RS_SM.SolverConfig(parallel = true, solver_mode = :dp8)
        b = RS_SM.SolverConfig(parallel = false)
        @test a.solver_mode === :dp8
        @test b == RS_SM.SolverConfig()
    end
    @test length(warned) == 1
    @test occursin("SolverConfig(parallel=)", only(warned))
    @test isempty(rs_warnings(() -> RS_SM.SolverConfig(parallel = true)))
    @test !isdefined(RS_SM.SolverConfig(), :parallel)
end

@testset "run_monte_carlo and run_constellation_ensemble drop parallel= and threads=" begin
    RS_PR._reset_removed_warnings!()
    warned = rs_warnings() do
        r = run_monte_carlo(identity, 1:3; threads = :auto, parallel = true)
        @test [s.value for s in r.samples] == [1, 2, 3]
        r = run_monte_carlo(identity, 1:3; threads = 2)
        @test [s.value for s in r.samples] == [1, 2, 3]
        # Nonsense is ignored, not validated.
        r = run_monte_carlo(identity, 1:2; threads = :fast)
        @test length(r.samples) == 2
    end
    @test count(w -> occursin("run_monte_carlo(threads=)", w), warned) == 1
    @test count(w -> occursin("run_monte_carlo(parallel=)", w), warned) == 1
    ensemble = rs_warnings() do
        SpaceAGORA.SimulationCampaigns.warn_removed_campaign_keywords("run_constellation_ensemble", nothing, 2)
    end
    @test occursin("run_constellation_ensemble(threads=)", only(ensemble))
end
