using Test
using SpaceAGORA
const PP_SPO = SpaceAGORA.SimulationModel.ParallelPolicy
const SE_SPO = SpaceAGORA.SimulationEngine

# Regression: with several solves running in one process, the spin barrier made a
# second sticky spinner pool from another thread. Each pool leaves only its
# creator's thread spinner-free, so two pools covered every thread, woken
# non-sticky tasks starved, and the run hung. Now: one pool per process, no spin
# barrier while more than one solve is in flight, loud error if forced on.
@testset "Spin barrier with overlapping solves" begin
    n = Threads.nthreads()
    if n < 3
        @test_skip n >= 3
    else
        # Failing precondition (old code): pools made from two different threads
        # pin spinners on all default threads except their creator's.
        all_tids = collect(Threads.threadpooltids(:default))
        a, b = all_tids[1], all_tids[2]
        covered = union(setdiff(all_tids, [a]), setdiff(all_tids, [b]))
        @test sort(covered) == sort(all_tids)

        @test PP_SPO.spin_barrier_allowed()
        PP_SPO.with_policy_context() do
            @test PP_SPO.spin_barrier_allowed()
            # One live pool: a second scope gets none.
            PP_SPO._spin_barrier_pool_for(:spin_overlap_test)
            @test length(PP_SPO._spin_barrier_pools) == 1
            second = fetch(Threads.@spawn PP_SPO.with_policy_context() do
                PP_SPO._spin_barrier_pool_for(:spin_overlap_test)
            end)
            @test second === nothing
            @test length(PP_SPO._spin_barrier_pools) == 1

            # Second solve in flight: barrier off, forced-on dispatch raises.
            PP_SPO.with_policy_context() do
                @test !PP_SPO.spin_barrier_allowed()
                err = try
                    PP_SPO.threaded_foreach_worker_spin((_w, _i) -> nothing, :spin_overlap_test, 8, n)
                    nothing
                catch e
                    e
                end
                @test err isa ErrorException
                @test occursin("SPACEAGORA_HARMONICS_BATCH_SPIN_BARRIER", err.msg)

                # Auto: a tuner that is on turns itself off.
                t = SpaceAGORA.SimulationModel.SpinBarrierTuner()
                SE_SPO._spin_barrier_tuner_reset!(t, true)
                t.on = true; t.incumbent = true; t.probing = false
                fake = (; shared_buffers=(; rhs_plan_step_cache=Ref{Any}(nothing), solve_width=Ref{Any}(nothing)))
                SE_SPO._spin_barrier_observe!(fake, t, Int64(1000))
                @test !t.on && !t.incumbent && !t.probing
            end
            @test PP_SPO.spin_barrier_allowed()
        end
        @test isempty(PP_SPO._spin_barrier_pools)
    end
end
