using Test
using SpaceAGORA

# Parallelism decisions travel in the run: SolverConfig(parallel=true), a
# campaign's outer split and a forced plan are scoped values, not environment
# variables. Two runs in one process, as tasks, must therefore never see each
# other's decisions, however their scopes overlap or end, and must leave the
# environment as they found it. These tests hold runs open at the same time
# and ask each what it sees.

const CF_SE = SpaceAGORA.SimulationEngine
const CF_PR = SpaceAGORA.ParallelProfiles
const CF_POL = SpaceAGORA.SimulationModel.ParallelPolicy

const CF_KEYS = [
    "SPACEAGORA_PARALLEL_POLICY_V2", "SPACEAGORA_PARALLEL_POLICY_ADAPTIVE",
    "SPACEAGORA_OUTER_PARALLEL_ACTIVE", "SPACEAGORA_INNER_THREAD_BUDGET",
    "SPACEAGORA_PARALLEL_PROFILE", "SPACEAGORA_RHS_EXECUTION_MODE",
]
cf_env() = Dict(k => get(ENV, k, nothing) for k in CF_KEYS)

# What the calling task resolves.
cf_view() = (flag = CF_PR.flag_policy_active(), v2 = CF_POL.policy_v2_enabled(),
             outer = CF_POL.outer_parallel_active(), budget = CF_POL.effective_inner_thread_budget(),
             forced = CF_PR.forced_plan())

# A scope that signals when it is inside and waits to be released, then returns
# what it saw. `entry(f)` opens the scope around `f`.
function cf_start(entry::Function; fail::Bool = false)
    inside = Channel{Nothing}(1)
    release = Channel{Nothing}(1)
    task = Threads.@spawn entry() do
        put!(inside, nothing)
        take!(release)
        fail && error("concurrent run failed")
        return cf_view()
    end
    take!(inside)
    return (task = task, release = release)
end

cf_flag_entry(f) = CF_SE._with_parallel_flag(f, true)
cf_engine_entry(f) = CF_SE._with_engine_env_overrides(
    CF_SE.SimulationEngineConfig(), () -> CF_SE._with_parallel_flag(f, true); parallel_flag = true)
cf_plain_entry(f) = f()

cf_finish(r) = (put!(r.release, nothing); fetch(r.task))

withenv((k => nothing for k in CF_KEYS)...) do
    before = cf_env()
    plain = cf_view()

    @testset "a flagged run and a plain run side by side" begin
        a = cf_start(cf_flag_entry)
        b = cf_start(cf_plain_entry)
        # Neither the flag nor the environment leaks into the other task, and
        # nothing was written to the environment.
        @test fetch(Threads.@spawn cf_view()) == plain
        @test cf_view() == plain
        @test cf_env() == before
        @test cf_finish(b) == plain
        seen = cf_finish(a)
        @test seen.flag && seen.v2 && !seen.outer
        @test cf_view() == plain
        @test cf_env() == before
    end

    @testset "overlapping flagged runs that finish out of order" begin
        a = cf_start(cf_flag_entry)
        b = cf_start(cf_flag_entry)
        @test cf_finish(a).flag
        # B is still running: its policy is still in place, A's end changed nothing.
        @test cf_finish(b).flag
        @test cf_view() == plain
        @test cf_env() == before
    end

    @testset "a flagged run that throws while another is active" begin
        a = cf_start(cf_flag_entry; fail = true)
        b = cf_start(cf_flag_entry)
        put!(a.release, nothing)
        @test_throws TaskFailedException fetch(a.task)
        @test cf_finish(b).flag
        a = cf_start(cf_flag_entry)
        b = cf_start(cf_flag_entry; fail = true)
        @test cf_finish(a).flag
        put!(b.release, nothing)
        @test_throws TaskFailedException fetch(b.task)
        @test cf_view() == plain
        @test cf_env() == before
    end

    @testset "the engine-config path and the plain flag path overlap" begin
        a = cf_start(cf_engine_entry)
        b = cf_start(cf_flag_entry)
        @test cf_finish(a).flag
        @test cf_finish(b).flag
        @test cf_view() == plain
        @test cf_env() == before
        @test CF_SE._engine_active_overrides_ref[] === nothing
        @test CF_SE._engine_active_config_ref[] === nothing
    end

    @testset "two runs with different forced plans do not see each other" begin
        width = min(2, Threads.nthreads())
        serial_entry = f -> CF_PR.with_forced_plan(f; rhs_mode = :serial, rhs_width = 1)
        flat_entry = f -> CF_PR.with_forced_plan(f; rhs_mode = :flat_constellation_effector_queue,
                                                 rhs_width = width)
        a = cf_start(serial_entry)
        b = cf_start(flat_entry)
        @test fetch(Threads.@spawn cf_view()) == plain
        seen_a = cf_finish(a)
        seen_b = cf_finish(b)
        @test seen_a.forced.rhs_mode === :serial && seen_a.budget == 1
        @test seen_b.forced.rhs_mode === :flat_constellation_effector_queue
        @test seen_b.budget == width
        @test cf_view() == plain
        @test cf_env() == before
    end

    @testset "a campaign's split and a plain run side by side" begin
        a = cf_start(f -> CF_PR.with_outer_split(f, 1))
        b = cf_start(cf_plain_entry)
        @test cf_finish(b) == plain
        seen = cf_finish(a)
        @test seen.outer && seen.budget == 1
        @test cf_view() == plain
        @test cf_env() == before
    end

    @testset "the flag's policy wins over an env_overrides entry for a variable it pins" begin
        cfg = CF_SE.SimulationEngineConfig(env_overrides = Dict("SPACEAGORA_PARALLEL_POLICY_V2" => "0"))
        seen = CF_SE._with_engine_env_overrides(cfg, cf_view; parallel_flag = true)
        @test !seen.flag   # the engine-config scope alone does not apply the flag
        seen = CF_SE._with_engine_env_overrides(cfg, () -> CF_SE._with_parallel_flag(cf_view, true);
                                                parallel_flag = true)
        @test seen.flag && seen.v2
        @test cf_env() == before
    end
end
