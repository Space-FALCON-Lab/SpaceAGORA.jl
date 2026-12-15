module ForcedPlanTests

# The scoped forcing hook. Each field must (a) beat the decision's environment
# variable inside `with_forced_plan`, (b) leave the decision where the
# environment put it outside the scope, and (c) be visible to tasks spawned
# inside the scope.

using Test
using SpaceAGORA

const PP = SpaceAGORA.ParallelProfiles
const POL = SpaceAGORA.SimulationModel.ParallelPolicy
const SE = SpaceAGORA.SimulationEngine
const CB = SpaceAGORA.SimulationModel.SimulationCallbacks

@testset "nothing is forced by default" begin
    @test PP.forced_plan() == PP.ForcedPlan()
    @test all(isnothing, getfield.(Ref(PP.forced_plan()), fieldnames(PP.ForcedPlan)))
end

@testset "a forced plan rejects values no decision can honor" begin
    @test_throws ArgumentError PP.ForcedPlan(rhs_mode = :bogus)
    @test_throws ArgumentError PP.ForcedPlan(gram_route = :threads)
    @test_throws ArgumentError PP.ForcedPlan(rhs_width = 0)
    @test_throws ArgumentError PP.ForcedPlan(cores = -1)
    @test_throws ArgumentError PP.ForcedPlan(memory_gb = 0.0)
    @test_throws ArgumentError PP.ForcedPlan(density = :maybe)
    @test_throws ArgumentError PP.ForcedPlan(scheduler = :guided)
end

@testset "the scope applies inside, restores outside, and reaches spawned tasks" begin
    PP.with_forced_plan(rhs_width = 3) do
        @test PP.forced_plan().rhs_width == 3
        @test fetch(Threads.@spawn PP.forced_plan().rhs_width) == 3
        # A nested scope states its own plan; it does not inherit the outer one.
        PP.with_forced_plan(cores = 2) do
            @test PP.forced_plan().rhs_width === nothing
        end
        @test PP.forced_plan().rhs_width == 3
    end
    @test PP.forced_plan().rhs_width === nothing
end

@testset "a forced rhs_mode is the only way to force the RHS route" begin
    @test SE._rhs_execution_mode_env() === :auto
    withenv("SPACEAGORA_RHS_EXECUTION_MODE" => "serial") do   # removed variable: ignored
        @test SE._rhs_execution_mode_env() === :auto
    end
    SpaceAGORA.ParallelProfiles.with_forced_plan(; rhs_mode=:flat_constellation_effector_queue) do
        @test SE._rhs_execution_mode_env() === :flat_constellation_effector_queue
        PP.with_forced_plan(rhs_mode = :serial) do
            @test SE._rhs_execution_mode_env() === :serial
        end
        @test SE._rhs_execution_mode_env() === :flat_constellation_effector_queue
    end
end

@testset "rhs_width acts as the inner thread budget" begin
    Threads.nthreads() >= 2 || return @test_skip "needs julia --threads>=2"
    withenv("SPACEAGORA_INNER_THREAD_BUDGET" => "2") do
        @test POL.effective_inner_thread_budget() == 2
        PP.with_forced_plan(rhs_width = 1) do
            @test POL.effective_inner_thread_budget() == 1
        end
        @test POL.effective_inner_thread_budget() == 2
    end
end

@testset "gram_route beats the pool switches" begin
    withenv("SPACEAGORA_GRAM_ISOLATED_POOL" => "auto", "SPACEAGORA_GRAM_PROCESS_POOL" => "auto") do
        modes() = (CB._gram_isolated_pool_mode(), CB._gram_process_pool_mode())
        @test modes() == (:auto, :auto)
        PP.with_forced_plan(gram_route = :serial) do
            @test modes() == (:off, :off)
        end
        PP.with_forced_plan(gram_route = :pool) do
            @test modes() == (:on, :off)
        end
        PP.with_forced_plan(gram_route = :process) do
            @test modes() == (:off, :on)
        end
        @test modes() == (:auto, :auto)
    end
end

@testset "trial beats SPACEAGORA_RHS_CALIBRATE" begin
    withenv("SPACEAGORA_RHS_CALIBRATE" => "force") do
        PP.with_forced_plan(trial = false) do
            @test SE._rhs_calibration_mode() === :off
        end
        @test SE._rhs_calibration_mode() === :force
    end
    withenv("SPACEAGORA_RHS_CALIBRATE" => "off") do
        PP.with_forced_plan(trial = true) do
            @test SE._rhs_calibration_mode() === :auto
        end
        @test SE._rhs_calibration_mode() === :off
    end
end

@testset "surface modes, adaptive, outer_active and scheduler replace the policy's defaults" begin
    @test (POL.policy_mode(:density), POL.adaptive_policy_enabled(), POL.outer_parallel_active(),
           POL.inner_scheduler_mode()) == (:auto, true, false, :static)
    PP.with_forced_plan(density = :on, adaptive = false, outer_active = true, scheduler = :dynamic) do
        @test POL.policy_mode(:density) === :on
        @test POL.policy_mode(:control) === :auto
        @test !POL.adaptive_policy_enabled() && !POL.policy_v2_enabled()
        @test POL.outer_parallel_active()
        @test POL.inner_scheduler_mode() === :dynamic
    end
    # Removed variables do not move any of them.
    withenv("SPACEAGORA_DENSITY_CALLBACK_PARALLEL" => "off", "SPACEAGORA_PARALLEL_POLICY_V2" => "0",
            "SPACEAGORA_OUTER_PARALLEL_ACTIVE" => "1") do
        @test POL.policy_mode(:density) === :auto
        @test POL.policy_v2_enabled() && !POL.outer_parallel_active()
    end
end

@testset "serial_plan is exactly serial at any thread count" begin
    PP.with_forced_plan(; PP.serial_plan()...) do
        @test SE._rhs_execution_mode_env() === :serial
        @test POL.effective_inner_thread_budget() == 1
        @test !POL.adaptive_policy_enabled()
        @test all(s -> POL.policy_mode(s) === :off, (:density, :control, :thermal, :multibody, :effector, :rhs_batch))
        @test SE._rhs_calibration_mode() === :off
    end
    # A baseline that differs in one field overrides it.
    @test PP.serial_plan(rhs_width = 2).rhs_width == 2
end

@testset "cores and memory_gb stand in for the machine" begin
    withenv("SPACEAGORA_MEMORY_BUDGET_GB" => "7") do
        real_cores = PP.usable_core_budget()
        PP.with_forced_plan(cores = real_cores + 5, memory_gb = 2.0) do
            @test PP.usable_core_budget() == real_cores + 5
            @test PP.memory_budget_bytes() == 2 * (1 << 30)
        end
        @test PP.usable_core_budget() == real_cores
        @test PP.memory_budget_bytes() == 7 * (1 << 30)
    end
end

# Policy checks read the plan on hot paths inside every campaign sample's outer
# split; a read there must not copy the plan to the heap.
@testset "reading the plan inside a scope does not allocate" begin
    reads() = (n = 0; for _ in 1:100; n += something(POL.forced_plan().adaptive, true); end; n)
    PP.with_outer_split(1) do
        reads()
        @test (@allocated reads()) == 0
    end
end

end # module
