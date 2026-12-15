using Test
using SpaceAGORA

# Parallelism decisions travel in the run: a campaign's outer split and a
# forced plan are scoped values, not environment variables. Two runs in one
# process, as tasks, must therefore never see each other's decisions, however
# their scopes overlap or end, and must leave the environment as they found it.
# These tests hold runs open at the same time and ask each what it sees.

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
cf_view() = (v2 = CF_POL.policy_v2_enabled(),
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

cf_serial_entry(f) = CF_PR.with_forced_plan(f; CF_PR.serial_plan()...)
cf_engine_entry(f) = CF_SE._with_engine_env_overrides(CF_SE.SimulationEngineConfig(), f)
cf_plain_entry(f) = f()

cf_finish(r) = (put!(r.release, nothing); fetch(r.task))

withenv((k => nothing for k in CF_KEYS)...) do
    before = cf_env()
    plain = cf_view()

    @testset "a forced serial run and a default run side by side" begin
        a = cf_start(cf_serial_entry)
        b = cf_start(cf_plain_entry)
        # Neither plan leaks into the other task, and nothing was written to
        # the environment.
        @test fetch(Threads.@spawn cf_view()) == plain
        @test cf_view() == plain
        @test cf_env() == before
        @test cf_finish(b) == plain
        seen = cf_finish(a)
        @test !seen.v2 && seen.budget == 1
        @test cf_view() == plain
        @test cf_env() == before
    end

    @testset "overlapping forced runs that finish out of order" begin
        a = cf_start(cf_serial_entry)
        b = cf_start(cf_serial_entry)
        @test cf_finish(a).budget == 1
        # B is still running: its plan is still in place, A's end changed nothing.
        @test cf_finish(b).budget == 1
        @test cf_view() == plain
        @test cf_env() == before
    end

    @testset "a forced run that throws while another is active" begin
        a = cf_start(cf_serial_entry; fail = true)
        b = cf_start(cf_serial_entry)
        put!(a.release, nothing)
        @test_throws TaskFailedException fetch(a.task)
        @test cf_finish(b).budget == 1
        a = cf_start(cf_serial_entry)
        b = cf_start(cf_serial_entry; fail = true)
        @test cf_finish(a).budget == 1
        put!(b.release, nothing)
        @test_throws TaskFailedException fetch(b.task)
        @test cf_view() == plain
        @test cf_env() == before
    end

    @testset "the engine-config path and a forced run overlap" begin
        a = cf_start(cf_engine_entry)
        b = cf_start(cf_serial_entry)
        @test cf_finish(a) == plain
        @test cf_finish(b).budget == 1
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
end
