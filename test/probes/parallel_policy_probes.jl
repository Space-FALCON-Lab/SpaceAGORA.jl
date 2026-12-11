using Test
using TOML

const REPO_ROOT = normpath(joinpath(@__DIR__, "..", ".."))

using SpaceAGORA
const SimulationModel = SpaceAGORA.SimulationModel
using .SimulationModel

const PP_PROBES = SimulationModel.ParallelPolicy

@testset "Parallel Policy Coverage Debt Probes" begin
    policy = PP_PROBES
    @test Threads.nthreads() > 1

    @testset "policy contexts and scopes" begin
        # Outside any scope the active context is the global one.
        @test policy._active_policy_context() === policy._global_policy_context[]
        global_scope_id = policy._active_policy_scope_id()
        @test global_scope_id == policy._policy_scope_id(policy._global_policy_context[])

        inner_scope_id = Ref{UInt}(0)
        result = policy.with_policy_context() do
            ctx = policy._active_policy_context()
            @test ctx !== policy._global_policy_context[]
            inner_scope_id[] = policy._active_policy_scope_id()
            @test inner_scope_id[] == policy._policy_scope_id(ctx)
            return :scope_return_probe
        end
        @test result === :scope_return_probe
        @test inner_scope_id[] != global_scope_id
        # After the scope closes the TLS entry is gone again.
        @test policy._active_policy_scope_id() == global_scope_id
    end

    @testset "threaded_foreach / worker / reduce (static)" begin
        withenv(
            "SPACEAGORA_INNER_THREAD_BUDGET" => "2",
            "SPACEAGORA_PARALLEL_POLICY_INNER_SCHEDULER" => "static",
            "SPACEAGORA_PARALLEL_POLICY_INNER_DYNAMIC_CHUNK" => nothing
        ) do
            # Empty input: body never runs.
            touched = Ref(false)
            @test policy.threaded_foreach(0, 4, idx -> (touched[] = true)) === nothing
            @test !touched[]

            # Serial fallback with allotment == 1 preserves ordering.
            serial_order = Int[]
            policy.threaded_foreach(4, 1, idx -> push!(serial_order, idx))
            @test serial_order == [1, 2, 3, 4]

            # Threaded static path, f-first argument order, num_items < allotment.
            acc_static = Base.Threads.Atomic{Int}(0)
            policy.threaded_foreach(idx -> Base.Threads.atomic_add!(acc_static, idx), 5, 8)
            @test acc_static[] == sum(1:5)

            # Errors inside worker bodies propagate out of the @sync.
            err_foreach = try
                policy.threaded_foreach(4, 2, idx -> error("foreach_static_probe"))
                nothing
            catch e
                e
            end
            @test err_foreach !== nothing

            # Worker-count helper edge cases.
            @test policy._thread_worker_count(0, 4) == 1
            @test policy._thread_worker_count(8, 1) == 1
            @test policy._thread_worker_count(8, 8) == 2
            @test policy._thread_worker_count(1, 8) == 1
            @test policy.thread_worker_count(3, 2) == 2

            # threaded_foreach_worker: empty, serial, threaded static partition.
            @test policy.threaded_foreach_worker(0, 2, (w, i) -> error("never")) === nothing
            worker_serial = Int[]
            policy.threaded_foreach_worker(3, 1, (w, i) -> push!(worker_serial, w))
            @test worker_serial == [1, 1, 1]
            worker_ids = zeros(Int, 5)
            policy.threaded_foreach_worker((w, i) -> (worker_ids[i] = w), 5, 2)
            @test all(i -> worker_ids[i] == mod1(i, 2), 1:5)

            # threaded_collect!: every slot filled with f(idx), independent of the
            # allotment (serial, 2 workers, more workers than items).
            for allot in (1, 2, 8)
                slots = fill(-1, 5)
                @test policy.threaded_collect!(slots, 5, allot, i -> 10 * i) === slots
                @test slots == [10, 20, 30, 40, 50]
            end
            empty_slots = Int[]
            @test policy.threaded_collect!(empty_slots, 0, 2, i -> error("never")) === empty_slots
            persist_slots = zeros(Float64, 6)
            policy.threaded_collect_persistent!(:probe_collect, persist_slots, 6, 2, i -> 0.5 * i)
            @test persist_slots == 0.5 .* (1:6)

            # threaded_reduce: empty returns init, serial, threaded static.
            reduce_empty = policy.threaded_reduce(
                0, 2,
                () -> Ref(7),
                (a, i) -> (a[] += i; nothing),
                (d, s) -> (d[] += s[]; nothing)
            )
            @test reduce_empty[] == 7
            reduce_serial = policy.threaded_reduce(
                5, 1,
                () -> Ref(0),
                (a, i) -> (a[] += i; nothing),
                (d, s) -> (d[] += s[]; nothing)
            )
            @test reduce_serial[] == sum(1:5)
            reduce_static = policy.threaded_reduce(
                6, 2,
                () -> Ref(0),
                (a, i) -> (a[] += i; nothing),
                (d, s) -> (d[] += s[]; nothing)
            )
            @test reduce_static[] == sum(1:6)
        end

        # Budget 0 means "use all threads".
        withenv("SPACEAGORA_INNER_THREAD_BUDGET" => "0") do
            @test policy._thread_worker_count(8, 8) == Threads.nthreads()
        end
    end

    @testset "threaded_foreach / worker / reduce (dynamic)" begin
        withenv(
            "SPACEAGORA_INNER_THREAD_BUDGET" => "2",
            "SPACEAGORA_PARALLEL_POLICY_INNER_SCHEDULER" => "dynamic",
            "SPACEAGORA_PARALLEL_POLICY_INNER_DYNAMIC_CHUNK" => "2"
        ) do
            acc_dyn = Base.Threads.Atomic{Int}(0)
            policy.threaded_foreach(7, 2, idx -> Base.Threads.atomic_add!(acc_dyn, idx))
            @test acc_dyn[] == sum(1:7)

            acc_dyn_w = Base.Threads.Atomic{Int}(0)
            seen_workers = zeros(Int, 7)
            policy.threaded_foreach_worker(7, 2, (w, i) -> begin
                seen_workers[i] = w
                Base.Threads.atomic_add!(acc_dyn_w, i)
            end)
            @test acc_dyn_w[] == sum(1:7)
            @test all(w -> w in (1, 2), seen_workers)

            reduce_dyn = policy.threaded_reduce(
                7, 2,
                () -> Ref(0),
                (a, i) -> (a[] += i; nothing),
                (d, s) -> (d[] += s[]; nothing)
            )
            @test reduce_dyn[] == sum(1:7)
        end
    end

    @testset "persistent channel pools" begin
        withenv(
            "SPACEAGORA_INNER_THREAD_BUDGET" => "2",
            "SPACEAGORA_CALLBACK_PERSISTENT_WORKERS" => "1",
            "SPACEAGORA_PARALLEL_POLICY_INNER_SCHEDULER" => "static",
            "SPACEAGORA_PARALLEL_POLICY_INNER_DYNAMIC_CHUNK" => nothing
        ) do
            scope_used = policy.with_policy_context() do
                scope_id = policy._active_policy_scope_id()

                acc = Base.Threads.Atomic{Int}(0)
                policy.threaded_foreach_persistent(:probe_chan, 6, 2) do idx
                    Base.Threads.atomic_add!(acc, idx)
                end
                # Second dispatch reuses the same pool (get! hit path).
                policy.threaded_foreach_persistent(
                    :probe_chan, 6, 2, idx -> Base.Threads.atomic_add!(acc, idx)
                )
                @test acc[] == 2 * sum(1:6)

                # Worker-id persistent variant with static partition check.
                ids = zeros(Int, 6)
                policy.threaded_foreach_worker_persistent(:probe_work, 6, 2) do w, i
                    ids[i] = w
                end
                @test all(i -> ids[i] == mod1(i, 2), 1:6)
                policy.threaded_foreach_worker_persistent(
                    :probe_work, 6, 2, (w, i) -> (ids[i] = -w)
                )
                @test all(i -> ids[i] == -mod1(i, 2), 1:6)

                # Error propagation through persistent dispatch (both loop kinds).
                err_chan = try
                    policy.threaded_foreach_persistent(
                        :probe_chan, 4, 2, idx -> error("persistent_chan_probe")
                    )
                    nothing
                catch e
                    e
                end
                @test err_chan isa Base.CapturedException
                err_work = try
                    policy.threaded_foreach_worker_persistent(
                        :probe_work, 4, 2, (w, i) -> error("persistent_work_probe")
                    )
                    nothing
                catch e
                    e
                end
                @test err_work isa Base.CapturedException

                # Dynamic scheduler routed through both persistent worker loops.
                withenv(
                    "SPACEAGORA_PARALLEL_POLICY_INNER_SCHEDULER" => "dynamic",
                    "SPACEAGORA_PARALLEL_POLICY_INNER_DYNAMIC_CHUNK" => "2"
                ) do
                    acc_dyn = Base.Threads.Atomic{Int}(0)
                    policy.threaded_foreach_persistent(
                        :probe_chan, 7, 2, idx -> Base.Threads.atomic_add!(acc_dyn, idx)
                    )
                    @test acc_dyn[] == sum(1:7)
                    acc_dyn_w = Base.Threads.Atomic{Int}(0)
                    policy.threaded_foreach_worker_persistent(
                        :probe_work, 7, 2, (w, i) -> Base.Threads.atomic_add!(acc_dyn_w, i)
                    )
                    @test acc_dyn_w[] == sum(1:7)
                end

                # Serial and empty fallbacks never touch the pool machinery.
                serial_hits = Ref(0)
                policy.threaded_foreach_persistent(:probe_chan, 3, 1, idx -> (serial_hits[] += 1))
                @test serial_hits[] == 3
                serial_wids = Int[]
                policy.threaded_foreach_worker_persistent(
                    :probe_work, 3, 1, (w, i) -> push!(serial_wids, w)
                )
                @test serial_wids == [1, 1, 1]
                @test policy.threaded_foreach_persistent(:probe_chan, 0, 2, idx -> error("never")) === nothing
                @test policy.threaded_foreach_worker_persistent(:probe_work, 0, 2, (w, i) -> error("never")) === nothing

                lock(policy._persistent_foreach_lock) do
                    @test haskey(policy._persistent_foreach_pools, (scope_id, :probe_chan))
                    @test haskey(policy._persistent_foreach_worker_pools, (scope_id, :probe_work))
                end
                return scope_id
            end

            # Scope teardown removed and shut down both pools.
            lock(policy._persistent_foreach_lock) do
                @test !haskey(policy._persistent_foreach_pools, (scope_used, :probe_chan))
                @test !haskey(policy._persistent_foreach_worker_pools, (scope_used, :probe_work))
            end
        end

        # Persistent workers disabled: falls back to plain threaded loops.
        withenv(
            "SPACEAGORA_INNER_THREAD_BUDGET" => "2",
            "SPACEAGORA_CALLBACK_PERSISTENT_WORKERS" => "0"
        ) do
            acc_off = Base.Threads.Atomic{Int}(0)
            policy.threaded_foreach_persistent(
                :probe_disabled, 5, 2, idx -> Base.Threads.atomic_add!(acc_off, idx)
            )
            @test acc_off[] == sum(1:5)
            acc_off_w = Base.Threads.Atomic{Int}(0)
            policy.threaded_foreach_worker_persistent(
                :probe_disabled, 5, 2, (w, i) -> Base.Threads.atomic_add!(acc_off_w, i)
            )
            @test acc_off_w[] == sum(1:5)
            global_id = policy._active_policy_scope_id()
            lock(policy._persistent_foreach_lock) do
                @test !haskey(policy._persistent_foreach_pools, (global_id, :probe_disabled))
                @test !haskey(policy._persistent_foreach_worker_pools, (global_id, :probe_disabled))
            end
        end

        # Direct pool constructors clamp to at least two workers.
        withenv(
            "SPACEAGORA_PARALLEL_POLICY_INNER_SCHEDULER" => "static",
            "SPACEAGORA_PARALLEL_POLICY_INNER_DYNAMIC_CHUNK" => nothing
        ) do
            pool_min = policy._create_persistent_foreach_pool(1)
            @test pool_min.workers == 2
            acc_direct = Base.Threads.Atomic{Int}(0)
            policy._threaded_foreach_persistent!(
                pool_min, 3, 2, idx -> Base.Threads.atomic_add!(acc_direct, idx)
            )
            @test acc_direct[] == sum(1:3)
            policy._shutdown_persistent_foreach_pool!(pool_min)

            wpool_min = policy._create_persistent_foreach_worker_pool(1)
            @test wpool_min.workers == 2
            ids_direct = zeros(Int, 4)
            policy._threaded_foreach_persistent!(
                wpool_min, 4, 2, (w, i) -> (ids_direct[i] = w)
            )
            @test all(i -> ids_direct[i] == mod1(i, 2), 1:4)
            policy._shutdown_persistent_foreach_pool!(wpool_min)
        end
        sleep(0.1)  # allow worker tasks to observe :stop before the process exits
    end

    @testset "spin barrier pools" begin
        # Serial and empty paths never allocate a pool.
        spin_serial = Int[]
        policy.threaded_foreach_worker_spin(:spin_probe_serial, 3, 1, (w, i) -> push!(spin_serial, w))
        @test spin_serial == [1, 1, 1]
        @test policy.threaded_foreach_worker_spin(:spin_probe_serial, 0, 2, (w, i) -> error("never")) === nothing

        withenv(
            "SPACEAGORA_INNER_THREAD_BUDGET" => "2",
            "SPACEAGORA_PARALLEL_POLICY_INNER_SCHEDULER" => "static",
            "SPACEAGORA_PARALLEL_POLICY_INNER_DYNAMIC_CHUNK" => nothing
        ) do
            spin_scope = policy.with_policy_context() do
                scope_id = policy._active_policy_scope_id()

                acc = Base.Threads.Atomic{Int}(0)
                seen = zeros(Int, 5)
                policy.threaded_foreach_worker_spin(:spin_probe, 5, 2) do w, i
                    seen[i] = w
                    Base.Threads.atomic_add!(acc, i)
                end
                @test acc[] == sum(1:5)
                @test all(i -> seen[i] == mod1(i, 2), 1:5)

                # Second dispatch reuses the cached pool (get! hit path).
                acc2 = Base.Threads.Atomic{Int}(0)
                policy.threaded_foreach_worker_spin(
                    :spin_probe, 4, 2, (w, i) -> Base.Threads.atomic_add!(acc2, i)
                )
                @test acc2[] == sum(1:4)

                # Pool-worker error surfaces as the original exception.
                @test_throws ErrorException policy.threaded_foreach_worker_spin(
                    :spin_probe, 4, 2,
                    (w, i) -> (w == 1 && error("spin_worker_probe"); nothing)
                )
                # Coordinator (last worker slot) error path.
                @test_throws ErrorException policy.threaded_foreach_worker_spin(
                    :spin_probe, 4, 2,
                    (w, i) -> (w == 2 && error("spin_coordinator_probe"); nothing)
                )
                # Both worker slots fail: exactly one error propagates and the
                # pool-worker error (lowest worker index) wins over the
                # coordinator's, per the per-worker error-slot ordering.
                both_err = try
                    policy.threaded_foreach_worker_spin(
                        :spin_probe, 4, 2,
                        (w, i) -> error("spin_both_probe_w$(w)")
                    )
                    nothing
                catch err
                    err
                end
                @test both_err isa ErrorException
                @test both_err.msg == "spin_both_probe_w1"
                # A prior round's error is not resurrected by a clean round.
                acc3 = Base.Threads.Atomic{Int}(0)
                policy.threaded_foreach_worker_spin(
                    :spin_probe, 4, 2, (w, i) -> Base.Threads.atomic_add!(acc3, i)
                )
                @test acc3[] == sum(1:4)

                # Dynamic scheduler dispatch through the spin barrier. A
                # rendezvous on each worker's first chunk guarantees both the
                # coordinator and the pool worker execute chunks (so the pool
                # worker's dynamic loop body is deterministically exercised).
                withenv(
                    "SPACEAGORA_PARALLEL_POLICY_INNER_SCHEDULER" => "dynamic",
                    "SPACEAGORA_PARALLEL_POLICY_INNER_DYNAMIC_CHUNK" => "1"
                ) do
                    entered = (Base.Threads.Atomic{Int}(0), Base.Threads.Atomic{Int}(0))
                    acc_dyn = Base.Threads.Atomic{Int}(0)
                    seen_dyn = zeros(Int, 8)
                    policy.threaded_foreach_worker_spin(:spin_probe, 8, 2) do w, i
                        if entered[w][] == 0
                            entered[w][] = 1
                            while entered[1][] + entered[2][] < 2
                                GC.safepoint()
                            end
                        end
                        seen_dyn[i] = w
                        Base.Threads.atomic_add!(acc_dyn, i)
                    end
                    @test acc_dyn[] == sum(1:8)
                    @test any(==(1), seen_dyn)
                    @test any(==(2), seen_dyn)
                end

                lock(policy._spin_barrier_lock) do
                    @test haskey(policy._spin_barrier_pools, (scope_id, :spin_probe))
                end
                return scope_id
            end

            lock(policy._spin_barrier_lock) do
                @test !haskey(policy._spin_barrier_pools, (spin_scope, :spin_probe))
            end
        end

        # Direct construction clamps workers to [1, nthreads-1]: spin workers
        # never yield, so oversubscribing past nthreads-1 would deadlock the
        # coordinator. Explicit shutdown afterwards.
        spool = policy._create_spin_barrier_pool(0)
        @test spool.workers == 1
        policy._shutdown_spin_barrier_pool!(spool)
        @test spool.stop[] == true
        spool_big = policy._create_spin_barrier_pool(Base.Threads.nthreads() + 7)
        @test spool_big.workers == max(1, Base.Threads.nthreads() - 1)
        policy._shutdown_spin_barrier_pool!(spool_big)
        @test spool_big.stop[] == true
        sleep(0.1)  # allow the spinning workers to observe stop and exit
    end

    @testset "scope teardown covers every pool dictionary" begin
        withenv(
            "SPACEAGORA_INNER_THREAD_BUDGET" => "2",
            "SPACEAGORA_CALLBACK_PERSISTENT_WORKERS" => "1",
            "SPACEAGORA_PARALLEL_POLICY_INNER_SCHEDULER" => "static"
        ) do
            all_scope = policy.with_policy_context() do
                scope_id = policy._active_policy_scope_id()
                acc = Base.Threads.Atomic{Int}(0)
                policy.threaded_foreach_persistent(
                    :probe_all, 4, 2, idx -> Base.Threads.atomic_add!(acc, idx)
                )
                policy.threaded_foreach_worker_persistent(
                    :probe_all, 4, 2, (w, i) -> Base.Threads.atomic_add!(acc, i)
                )
                policy.threaded_foreach_worker_spin(
                    :probe_all, 4, 2, (w, i) -> Base.Threads.atomic_add!(acc, i)
                )
                @test acc[] == 3 * sum(1:4)
                lock(policy._persistent_foreach_lock) do
                    @test haskey(policy._persistent_foreach_pools, (scope_id, :probe_all))
                    @test haskey(policy._persistent_foreach_worker_pools, (scope_id, :probe_all))
                end
                lock(policy._spin_barrier_lock) do
                    @test haskey(policy._spin_barrier_pools, (scope_id, :probe_all))
                end
                return scope_id
            end
            lock(policy._persistent_foreach_lock) do
                @test !haskey(policy._persistent_foreach_pools, (all_scope, :probe_all))
                @test !haskey(policy._persistent_foreach_worker_pools, (all_scope, :probe_all))
            end
            lock(policy._spin_barrier_lock) do
                @test !haskey(policy._spin_barrier_pools, (all_scope, :probe_all))
            end
        end
        sleep(0.1)
    end

    @testset "thread_execution env toggles" begin
        withenv("SPACEAGORA_CALLBACK_PERSISTENT_WORKERS" => nothing) do
            @test policy.callback_persistent_workers_enabled() == true
        end
        withenv("SPACEAGORA_CALLBACK_PERSISTENT_WORKERS" => "0") do
            @test policy.callback_persistent_workers_enabled() == false
        end
        withenv("SPACEAGORA_HARMONICS_BATCH_SPIN_BARRIER" => nothing) do
            @test policy.harmonics_batch_spin_barrier_enabled() == false
        end
        withenv("SPACEAGORA_HARMONICS_BATCH_SPIN_BARRIER" => "1") do
            @test policy.harmonics_batch_spin_barrier_enabled() == true
        end
    end
end
