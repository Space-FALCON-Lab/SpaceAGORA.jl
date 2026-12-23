using Test
using SpaceAGORA

const _PT_PP = SpaceAGORA.SimulationModel.ParallelPolicy

# Channel-pool workers sit on the threads beyond the inner budget (see
# _pool_pin_first_thread). Needs `-t 4` or more; run at `-t 6`.
@testset "persistent pool task pinning" begin
    nthr = Threads.nthreads()
    if nthr >= 4 && _PT_PP.callback_persistent_workers_enabled()
        budget = 2
        with_budget(f, b) = withenv(f, "SPACEAGORA_INNER_THREAD_BUDGET" => string(b))

        @testset "workers run on spare threads only" begin
            seen = Set{Int}()
            lk = ReentrantLock()
            _PT_PP.with_policy_context() do
                with_budget(budget) do
                    for _ in 1:200
                        # Static slot 1 is the caller's; slot 2 runs on a pool worker.
                        _PT_PP.threaded_foreach_persistent(:pin_test, 2, budget; scheduler=:static, caller_share=true) do i
                            i == 1 || lock(() -> push!(seen, Threads.threadid()), lk)
                            sleep(0.0005)
                        end
                    end
                end
            end
            @test !isempty(seen)
            @test issubset(seen, (budget + 1):nthr)
        end

        @testset "no spare thread: not pinned" begin
            _PT_PP.with_policy_context() do
                with_budget(nthr) do
                    @test _PT_PP._pool_pin_first_thread() == 0
                end
            end
        end

        @testset "fewer spare threads than the budget: not pinned" begin
            _PT_PP.with_policy_context() do
                with_budget(nthr ÷ 2 + 1) do
                    @test _PT_PP._pool_pin_first_thread() == 0
                end
            end
        end

        @testset "several solves: not pinned" begin
            _PT_PP.with_policy_context() do
                _PT_PP.with_policy_context() do
                    with_budget(budget) do
                        @test _PT_PP._pool_pin_first_thread() == 0
                    end
                end
                with_budget(budget) do
                    @test _PT_PP._pool_pin_first_thread() == budget + 1
                end
            end
        end

        @testset "campaign sample: not pinned" begin
            _PT_PP.with_policy_context() do
                with_budget(budget) do
                    _PT_PP.ParallelProfiles.with_outer_split(nothing) do
                        @test _PT_PP.outer_parallel_active()
                        @test _PT_PP._pool_pin_first_thread() == 0
                    end
                end
            end
        end

        @testset "same results pinned and unpinned" begin
            function squares(b)
                acc = zeros(Int, 50)
                _PT_PP.with_policy_context() do
                    with_budget(b) do
                        _PT_PP.threaded_foreach_persistent(:pin_sum, 50, budget; caller_share=true) do i
                            acc[i] = i^2
                        end
                    end
                end
                return acc
            end
            @test squares(budget) == squares(nthr) == (1:50) .^ 2
        end
    end
end
