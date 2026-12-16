using Test
using SpaceAGORA
using Polyester
const PP_SBY = SpaceAGORA.SimulationModel.ParallelPolicy

# Regression (2026-10-09). The spin-barrier pool's workers keep spinning between
# dispatches. They used to poll with GC.safepoint() only, never yielding, so a
# task pinned to one of their threads could never run. Polyester's `@batch`
# pins its workers to threads: the RHS calibration sweep (predictive / R7
# profiles) timed a flat harmonics candidate on the spin pool and then a
# satellite_batch candidate through `@batch`, and the solve hung for good with
# two threads at 100% (TRX50 job 20261008-115111-1480699, 25 h, and reproduced
# on the workstation at 2 threads).
#
# Without the fix this test fails by timeout, not by hanging: it stops the
# spinners afterwards, which releases the pinned task.
@testset "Spin-barrier workers do not starve thread-pinned tasks" begin
    n = Threads.nthreads()
    if n < 2
        @test_skip n >= 2   # needs two or more default threads
    else
        # Which thread a spinner lands on is up to the scheduler, so at 2 threads one
        # trial can miss the thread Polyester needs. Several trials, 20 s each.
        for trial in 1:4
            hits = zeros(Int, 8n)
            # Creates the spin pool (nthreads-1 workers) and leaves its workers spinning.
            PP_SBY.threaded_foreach_worker_spin(:spin_yield_regression, n, n) do _w, _i
                nothing
            end
            done = Threads.Atomic{Bool}(false)
            pool = Threads.nthreads(:interactive) > 0 ? :interactive : :default
            batch = Threads.@spawn pool begin
                Polyester.@batch per=thread for i in 1:(8n)
                    hits[i] += 1
                end
                done[] = true
            end
            status = timedwait(() -> done[], 20.0; pollint=0.05)
            # Stop the spinners either way, so a failure cannot leave the process hung.
            PP_SBY._destroy_persistent_foreach_scope!(PP_SBY._active_policy_scope_id())
            wait(batch)
            @test status === :ok
            @test all(==(1), hits)
            status === :ok || break
        end
    end
end

# Under SPACEAGORA_HARMONICS_BATCH_SPIN_BARRIER=auto a solve that turns the
# barrier off releases its pool, so the spinners stop holding threads; the next
# dispatch creates a fresh one, and a caller holding the released pool is
# refused rather than left waiting on workers that have exited.
@testset "Released spin pool stops, and the next dispatch gets a new one" begin
    n = max(2, Threads.nthreads())
    key = PP_SBY._persistent_pool_key(:spin_release)
    seen = zeros(Int, n)
    PP_SBY.threaded_foreach_worker_spin((_w, i) -> (seen[i] += 1), :spin_release, n, n)
    Threads.nthreads() > 1 && @test haskey(PP_SBY._spin_barrier_pools, key)
    old = get(PP_SBY._spin_barrier_pools, key, nothing)
    PP_SBY.release_spin_barrier_pool!(:spin_release)
    @test !haskey(PP_SBY._spin_barrier_pools, key)
    PP_SBY.release_spin_barrier_pool!(:spin_release)          # no pool: a no-op
    if old !== nothing
        @test old.stop[]
        @test PP_SBY._spin_barrier_dispatch!(old, n, n, (_w, _i) -> error("never")) == false
    end
    PP_SBY.threaded_foreach_worker_spin((_w, i) -> (seen[i] += 1), :spin_release, n, n)
    @test all(==(2), seen)
    PP_SBY._destroy_persistent_foreach_scope!(PP_SBY._active_policy_scope_id())
end

# Workers beyond the width of the latest dispatch park instead of spinning; workers
# within it keep spinning through idle gaps (parking them cost 3-16% on
# harmonics-only rows, whose serial gaps between regions exceed 50 us). A
# dispatch that widens again wakes the parked workers: every item is processed
# once, at every width, over many rounds with gaps.
@testset "Spin-barrier workers beyond the width park, workers within it do not" begin
    n = Threads.nthreads()
    if n < 3
        @test_skip n >= 3
    else
        source = :spin_park
        run_round(items, width) = begin
            seen = zeros(Int, items)
            PP_SBY.threaded_foreach_worker_spin((_w, i) -> (seen[i] += 1), source, items, width)
            seen
        end
        run_round(n, n)    # creates the pool
        pool = PP_SBY._spin_barrier_pool_for(source)
        @test pool !== nothing
        # Full width: nobody parks, even through a gap far beyond the old 50 us budget.
        sleep(0.001)
        @test !any(a -> a[], pool.parked)
        run_round(n, n)
        # Narrowed width: the workers beyond it park, those within it do not.
        run_round(n, 3)
        w = pool.width[]
        @test w < pool.workers
        @test timedwait(() -> all(a -> a[], pool.parked[(w + 1):end]), 20.0; pollint=0.01) === :ok
        sleep(0.001)
        @test !any(a -> a[], pool.parked[1:w])
        for round in 1:60
            width = 2 + round % (n - 1)
            items = 3 * n + round
            round % 3 == 0 && sleep(0.001)
            @test all(==(1), run_round(items, width))
        end
        # Widening wakes the parked workers.
        run_round(n, 3)
        @test all(==(1), run_round(3 * n, n))
        PP_SBY._destroy_persistent_foreach_scope!(PP_SBY._active_policy_scope_id())
    end
end

# Regression: a worker parking at the instant of a dispatch must not sleep
# through it. The park (store flag, load generation) and the dispatch (bump
# generation, load flag) race as a store-buffering pair, so without a full
# fence on both sides the dispatcher occasionally skips the wake while the
# parker misses the bump, and the coordinator spins on done_count forever (a
# 32-thread benchmark hung for 45 minutes). Alternating the width between
# narrow and full with short jittered gaps puts a widening dispatch at the
# instant the beyond-width workers park. The window is a few nanoseconds, so
# this is a stress test: it did not fail on the unfenced code in one 12-thread
# run, and guards against gross regressions of the park protocol.
# A watchdog task releases the coordinator after 60 s, so a regression fails
# the test instead of hanging it.
@testset "Spin-barrier dispatch racing a park is not lost" begin
    n = Threads.nthreads()
    if n < 3
        @test_skip n >= 3
    else
        source = :spin_park_race
        # Defined before the pool exists: workers run in the world age of their
        # creation and cannot call a closure defined after it.
        seen = zeros(Int, n)
        count_item = (_w, i) -> (seen[i] += 1)
        PP_SBY.threaded_foreach_worker_spin(count_item, source, n, n)
        pool = PP_SBY._spin_barrier_pool_for(source)
        seen .= 0
        finished = Threads.Atomic{Bool}(false)
        timed_out = Threads.Atomic{Bool}(false)
        watchdog = Threads.@spawn begin
            deadline = time_ns() + 60_000_000_000
            while !finished[] && time_ns() < deadline
                yield()
            end
            if !finished[]
                timed_out[] = true
                Threads.atomic_add!(pool.done_count, 10^6)   # releases the coordinator
            end
        end
        rounds = 0
        while rounds < 20_000 && !timed_out[]
            rounds += 1
            gap_end = time_ns() + (rounds * 7919) % 40_000
            while time_ns() < gap_end
            end
            width = rounds % 2 == 0 ? n : 2
            PP_SBY.threaded_foreach_worker_spin(count_item, source, n, width)
        end
        finished[] = true
        wait(watchdog)
        @test !timed_out[]
        @test all(==(rounds), seen)
        PP_SBY._destroy_persistent_foreach_scope!(PP_SBY._active_policy_scope_id())
    end
end
