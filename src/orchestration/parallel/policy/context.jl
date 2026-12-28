@inline function _active_policy_context()::PolicyContext
    # Dictionary lookup rather than the throwing accessor.
    #
    # `Base.task_local_storage(key)` raises KeyError when the key is absent, and
    # absent is the common case: a scoped PolicyContext exists only inside
    # with_policy_context, while every solve outside one -- including every
    # Distributed worker in a process-routed campaign -- falls through to the
    # global context. Wrapping that in try/catch therefore threw and caught an
    # exception on the hot path, measured at 1.96 us per call against 9.8 ns for
    # the lock this sits beside, and it is invoked at least twice per policy
    # decision. Replacing it took a forced-region decision from 5.6 us to 0.9 us
    # and _record_policy_decision! from 2.25 us to 0.12 us.
    #
    # Behaviour is unchanged, including the isa guard below, which still covers a
    # key collision holding a non-PolicyContext value.
    ctx = get(Base.task_local_storage(), _policy_context_tls_key, nothing)
    if ctx isa PolicyContext
        return ctx
    end
    return _global_policy_context[]
end

@inline function _policy_scope_id(ctx::PolicyContext)::UInt
    return UInt(objectid(ctx))
end

# The run's scoped context, read off the ODE params' shared buffers, or
# `nothing` when the run did not capture one (SPACEAGORA_PARALLEL_POLICY_V2 off,
# or hand-built params with no buffers).
#
# This exists because task-local storage does not cross task boundaries. The
# per-satellite effector observation runs inside Polyester `@batch` bodies, so
# `_active_policy_context()` there answers the GLOBAL context: the observation
# takes the global lock and writes its elapsed-time EMA where the decision path
# -- running in the solver task, in the scoped context -- never reads it. A
# caller that has the params passes this result as `ctx` to
# `record_policy_observation!`, and the observation lands beside its decision.
#
# `hasproperty` on a concrete params type folds at compile time, so on the
# ordinary path this is one field read and one `isa`.
@inline function policy_context_hint(p)::Union{Nothing, PolicyContext}
    (p !== nothing && hasproperty(p, :shared_buffers)) || return nothing
    sb = getproperty(p, :shared_buffers)
    hasproperty(sb, :policy_context) || return nothing
    c = sb.policy_context[]
    return c isa PolicyContext ? c : nothing
end

@inline function _active_policy_scope_id()::UInt
    return _policy_scope_id(_active_policy_context())
end

function _persistent_foreach_worker_loop(
    worker_id::Int,
    request_channel::Channel{Any},
    done_channel::Channel{Any}
)::Nothing
    while true
        request = take!(request_channel)
        if request === :stop
            return nothing
        end

        captured = nothing
        try
            num_items = request.num_items
            active_workers = request.active_workers
            scheduler = request.scheduler
            chunk = request.chunk
            f = request.f
            if scheduler == :dynamic
                next_index = request.next_index
                @inbounds while true
                    start_idx = Threads.atomic_add!(next_index, chunk)
                    start_idx > num_items && break
                    stop_idx = min(num_items, start_idx + chunk - 1)
                    for idx in start_idx:stop_idx
                        f(idx)
                    end
                end
            else
                @inbounds for idx in worker_id:active_workers:num_items
                    f(idx)
                end
            end
        catch err
            captured = Base.CapturedException(err, catch_backtrace())
        end
        put!(done_channel, captured)
    end
end

function _persistent_foreach_worker_loop_w(
    worker_id::Int,
    request_channel::Channel{Any},
    done_channel::Channel{Any}
)::Nothing
    while true
        request = take!(request_channel)
        if request === :stop
            return nothing
        end

        captured = nothing
        try
            # The request is read from an untyped channel; the barrier lets `f` be
            # called with its concrete type instead of boxing `(worker_id, idx)` per item.
            _spin_run_request!(worker_id, request)
        catch err
            captured = Base.CapturedException(err, catch_backtrace())
        end
        put!(done_channel, captured)
    end
end

# Thread (1-based) of the first spare thread that channel-pool workers are pinned
# to, or 0 for no pinning. The spare threads are budget+1..nthreads: the RHS
# spin pool's active spinners and the coordinator sit on threads 1..budget, and
# its spinners beyond the width are parked.
#
# Why pin: workers are plain tasks, and a `put!` to a sleeping one makes Julia
# wake every sleeping thread. At -t 64 with a budget of 4 (laser-linked 8+8
# case) the 60 spare threads woke ~24,000 times each per run, ~65 cores stayed
# awake and the boost clock fell from 5405 to 4753 MHz (67.6 s). Pinned to the
# spare threads the wake-ups dropped to ~400 per thread, the clock held and the
# run took 56.9 s with the same final state.
#
# No pinning when
#   - no thread is spare (budget = nthreads, e.g. the Mars runs): pinned workers
#     would share threads with the RHS spinners, whose periodic yield() held a
#     thread ~13 ms; an unpinned worker can move away from them;
#   - fewer spare threads than the budget: a dispatch up to the budget wide
#     would put several workers on one sticky thread and run them one after
#     another (at 12 threads and budget 8, a width-8 dispatch would share 4
#     threads); the worker pool has no caller slot, so it needs `budget` of them;
#   - another solve may run (several scopes in flight, or a campaign sample):
#     the threads beyond this solve's budget belong to those solves.
#
# All pools map worker w to the same spare thread. The one nested dispatch is
# the :rhs_gram_batch worker pool opened by the GRAM track-cache refresh
# (callbacks/gram_track_cache/refresh.jl) inside a :density_callback item, and
# only with the isolated GRAM pool forced on. Safe: the outer worker blocks in
# `take!` on the inner done channel, or in `lock` on the inner run lock, and both
# yield its thread to the inner worker sticky to it; nothing on these paths
# busy-waits. An inner worker can queue behind an outer worker that is still
# computing, which costs time, not progress.
function _pool_pin_first_thread()::Int
    budget = effective_inner_thread_budget()
    Threads.nthreads() - budget >= budget || return 0
    (_solves_in_flight[] > 1 || outer_parallel_active()) && return 0
    return budget + 1
end

# Starts one pool worker task: on spare thread `first_thread + mod(worker_id-1,
# nspare)` when `first_thread > 0`, else as an ordinary spawned task.
function _spawn_pool_task(body::Function, worker_id::Int, first_thread::Int)::Task
    first_thread <= 0 && return Threads.@spawn body()
    nspare = Threads.nthreads() - first_thread + 1
    task = Task(body)
    task.sticky = true
    ccall(:jl_set_task_tid, Cint, (Any, Cint), task, first_thread - 1 + mod(worker_id - 1, nspare))
    schedule(task)
    return task
end

function _create_persistent_foreach_worker_pool(workers::Int, first_thread::Int=0)::_PersistentForeachPool
    workers = max(2, workers)
    request_channels = [Channel{Any}(1) for _ in 1:workers]
    done_channel = Channel{Any}(workers)
    pool = _PersistentForeachPool(
        workers=workers,
        request_channels=request_channels,
        done_channel=done_channel
    )
    @inbounds for worker_id in 1:workers
        _spawn_pool_task(worker_id, first_thread) do
            _persistent_foreach_worker_loop_w(worker_id, request_channels[worker_id], done_channel)
        end
    end
    return pool
end

function _create_persistent_foreach_pool(workers::Int, first_thread::Int=0)::_PersistentForeachPool
    workers = max(2, workers)
    request_channels = [Channel{Any}(1) for _ in 1:workers]
    done_channel = Channel{Any}(workers)
    pool = _PersistentForeachPool(
        workers=workers,
        request_channels=request_channels,
        done_channel=done_channel
    )
    @inbounds for worker_id in 1:workers
        _spawn_pool_task(worker_id, first_thread) do
            _persistent_foreach_worker_loop(worker_id, request_channels[worker_id], done_channel)
        end
    end
    return pool
end

function _shutdown_persistent_foreach_pool!(pool::_PersistentForeachPool)::Nothing
    lock(pool.run_lock) do
        @inbounds for channel in pool.request_channels
            put!(channel, :stop)
        end
    end
    return nothing
end

# ---------------------------------------------------------------------------
# Spin-barrier pool: worker loop, creation, dispatch, teardown.
# ---------------------------------------------------------------------------

# One poll of a spin loop. Mostly a GC safepoint; every 1024th poll a yield().
#
# The pool's workers spin for the life of the pool, between dispatches too. Polling
# with GC.safepoint() alone never gives the thread up, so a task pinned to that
# thread could never run: Polyester's `@batch` workers are pinned, and the RHS
# calibration sweep (predictive / R7 profiles) times a satellite_batch candidate
# after a flat harmonics one on this pool. That hung for good (TRX50 job
# 20261008-115111-1480699; test/unit/parallel/spin_barrier_yield_tests.jl). A
# periodic yield lets such a task run; the 1023 polls in between keep the wake
# latency of the spin barrier.
@inline function _spin_poll!(polls::Int)::Int
    polls += 1
    if polls & 1023 == 0
        yield()
    else
        GC.safepoint()
    end
    return polls
end

# Function barrier: `pool.request` is a Ref{Any}, so reading fields in the loop
# above boxes every one of them on every dispatch. Specializing here on the
# request's concrete type removes those per-worker, per-call allocations.
function _spin_run_request!(worker_id::Int, request)::Nothing
    num_items      = request.num_items
    active_workers = request.active_workers
    scheduler      = request.scheduler
    chunk          = request.chunk
    f              = request.f
    if scheduler == :dynamic
        next_index = request.next_index
        @inbounds while true
            start_idx = Threads.atomic_add!(next_index, chunk)
            start_idx > num_items && break
            stop_idx = min(num_items, start_idx + chunk - 1)
            for idx in start_idx:stop_idx
                f(worker_id, idx)
            end
        end
    else
        @inbounds for idx in worker_id:active_workers:num_items
            f(worker_id, idx)
        end
    end
    return nothing
end

# Sleep until worker `w`'s generation moves past `my_gen` (or the pool stops).
#
# No lost wake-up: the parker sets `parked[w]` and re-checks the generation
# while holding the condition's lock, and waits on that same lock. The
# dispatcher first bumps the generation, then reads `parked[w]`:
#   - it reads true: it takes the lock, which the parker holds until `wait`
#     has released it, so the notify finds the parker already waiting;
#   - it reads false: the parker's store comes later, so its re-check sees the
#     bumped generation and does not wait.
# This is a store-buffering pattern (each side stores, then loads the other's
# variable), so it needs a full fence on both sides: Threads.Atomic loads are
# acquire and stores release, which still let the parker's flag store sit in
# the store buffer while its generation load runs. Without the fence the
# dispatcher reads false, the parker reads the old generation, and the parker
# sleeps through the dispatch while the coordinator spins on done_count.
function _park_spinner!(pool::_SpinBarrierPool, w::Int, my_gen::Int)::Nothing
    cond = pool.park_conds[w]
    lock(cond)
    try
        pool.parked[w][] = true
        Threads.atomic_fence()
        while pool.worker_gen[w][] == my_gen && !pool.stop[]
            wait(cond)
        end
        pool.parked[w][] = false
    finally
        unlock(cond)
    end
    return nothing
end

# Wake worker `w` if it is parked. Call after bumping its generation and a
# Threads.atomic_fence() (see _park_spinner!).
@inline function _wake_spinner!(pool::_SpinBarrierPool, w::Int)::Nothing
    if pool.parked[w][]
        cond = pool.park_conds[w]
        lock(cond)
        try
            notify(cond)
        finally
            unlock(cond)
        end
    end
    return nothing
end

function _spin_barrier_worker_loop_w(worker_id::Int, pool::_SpinBarrierPool)::Nothing
    my_gen = 0
    polls = 0
    while true
        # Spin-poll until the coordinator bumps our generation counter. Workers
        # inside the dispatched width keep spinning (and yielding, see
        # _spin_poll!) between regions: the gap between regions of one solve can
        # exceed the cost of a condition-variable wake, which measured 3-16%
        # slower on harmonics-only rows when they parked. Only workers beyond
        # the width, which the plan does not use, park.
        while pool.worker_gen[worker_id][] == my_gen
            pool.stop[] && return nothing
            polls = _spin_poll!(polls)
            if polls & 63 == 0 && worker_id > pool.width[]
                _park_spinner!(pool, worker_id, my_gen)
            end
        end
        my_gen += 1
        pool.stop[] && return nothing

        request = pool.request[]
        captured = nothing
        try
            _spin_run_request!(worker_id, request)
        catch err
            captured = Base.CapturedException(err, catch_backtrace())
        end
        # Record the round's outcome in this worker's private slot (clearing any
        # stale error), then signal done. The atomic_add! release-publishes the
        # slot write; the coordinator reads slots only after the barrier.
        pool.errors[worker_id] = captured
        Threads.atomic_add!(pool.done_count, 1)
    end
end

function _create_spin_barrier_pool(workers::Int)::_SpinBarrierPool
    # Spin workers busy-wait without yielding, so the pool must leave one Julia
    # thread free for the coordinator; more spinners than that would deadlock.
    workers = max(1, min(workers, Threads.nthreads() - 1))
    pool = _SpinBarrierPool(workers)
    # One spinner per thread, none on the creating (coordinator's) thread. Left
    # to the scheduler, spinners could start out sharing a thread and stay that
    # way for a whole solve, since each only yields every 1024 polls: measured
    # at 256 spacecraft on 12 threads, 300 us per RHS call instead of 80.
    tids = filter(!=(Threads.threadid()), collect(Threads.threadpooltids(:default)))
    @inbounds for worker_id in 1:workers
        task = Task(() -> _spin_barrier_worker_loop_w(worker_id, pool))
        task.sticky = true
        if worker_id <= length(tids)
            ccall(:jl_set_task_tid, Cint, (Any, Cint), task, tids[worker_id] - 1)
        end
        schedule(task)
    end
    return pool
end

function _spin_barrier_dispatch!(
    pool::_SpinBarrierPool,
    num_items::Int,
    workers::Int,
    f::F,
) where {F <: Function}
    # The coordinator executes the last worker slot itself; only workers-1 pool
    # tasks are signalled. This ensures the coordinator's Julia thread is never
    # blocked waiting for a pool task that has no thread to run on.
    pool_workers = workers - 1
    scheduler  = inner_scheduler_mode()
    chunk      = inner_dynamic_chunk_size()
    next_index = Threads.Atomic{Int}(1)
    lock(pool.run_lock) do
        # Released while this caller waited for the lock: no workers left.
        pool.stop[] && return false
        pool.request[] = (
            num_items      = num_items,
            active_workers = workers,
            scheduler      = scheduler,
            chunk          = chunk,
            next_index     = next_index,
            f              = f,
        )
        # Signal pool workers to start; wake those that parked.
        pool.width[] = pool_workers
        @inbounds for w in 1:pool_workers
            Threads.atomic_add!(pool.worker_gen[w], 1)
        end
        Threads.atomic_fence()
        @inbounds for w in 1:pool_workers
            _wake_spinner!(pool, w)
        end
        # Coordinator executes the last worker slot (worker_id = workers).
        coordinator_error = nothing
        try
            if scheduler == :dynamic
                @inbounds while true
                    start_idx = Threads.atomic_add!(next_index, chunk)
                    start_idx > num_items && break
                    stop_idx = min(num_items, start_idx + chunk - 1)
                    for idx in start_idx:stop_idx
                        f(workers, idx)
                    end
                end
            else
                @inbounds for idx in workers:workers:num_items
                    f(workers, idx)
                end
            end
        catch err
            coordinator_error = err
        end
        # Spin-wait for pool workers to finish (yielding now and then; see _spin_poll!).
        polls = 0
        while pool.done_count[] < pool_workers
            polls = _spin_poll!(polls)
        end
        Threads.atomic_sub!(pool.done_count, pool_workers)
        # Propagate the first pool-worker error (by worker index), then any
        # coordinator error. Each slot is written by exactly one worker.
        @inbounds for w in 1:pool_workers
            captured = pool.errors[w]
            if captured !== nothing
                throw(captured.ex)
            end
        end
        if coordinator_error !== nothing
            throw(coordinator_error)
        end
        return true
    end
end

function _shutdown_spin_barrier_pool!(pool::_SpinBarrierPool)::Nothing
    pool.stop[] = true
    # Bump all worker generations so they wake from their spin-poll and see stop.
    @inbounds for w in eachindex(pool.worker_gen)
        Threads.atomic_add!(pool.worker_gen[w], 1)
    end
    Threads.atomic_fence()
    @inbounds for w in eachindex(pool.worker_gen)
        _wake_spinner!(pool, w)
    end
    return nothing
end

# The spin barrier may run only while at most one solve is in flight. Pools of
# two scopes pin spinners on every default thread (each leaves only its creator's
# thread free), so woken non-sticky tasks starve and the process hangs.
@inline spin_barrier_allowed()::Bool = _solves_in_flight[] <= 1

# At most one live pool per process: a requester whose key has no pool while
# another exists gets `nothing` and must use the channel pool.
function _spin_barrier_pool_for(source::Symbol)::Union{Nothing, _SpinBarrierPool}
    key = _persistent_pool_key(source)
    lock(_spin_barrier_lock) do
        isempty(_spin_barrier_pools) || haskey(_spin_barrier_pools, key) || return nothing
        return get!(_spin_barrier_pools, key) do
            # Pool needs nthreads-1 workers: the coordinator occupies 1 thread itself,
            # so only nthreads-1 threads are available for spinning pool tasks.
            _create_spin_barrier_pool(max(1, Threads.nthreads() - 1))
        end
    end
end

function _destroy_persistent_foreach_scope!(scope_id::UInt)::Nothing
    channel_pools = _PersistentForeachPool[]
    spin_pools    = _SpinBarrierPool[]
    lock(_persistent_foreach_lock) do
        for dict in (_persistent_foreach_pools, _persistent_foreach_worker_pools)
            stale_keys = Tuple{UInt, Symbol, Int}[]
            for (key, pool) in dict
                if key[1] == scope_id
                    push!(stale_keys, key)
                    push!(channel_pools, pool)
                end
            end
            @inbounds for key in stale_keys
                delete!(dict, key)
            end
        end
    end
    lock(_spin_barrier_lock) do
        stale_keys = Tuple{UInt, Symbol}[]
        for (key, pool) in _spin_barrier_pools
            if key[1] == scope_id
                push!(stale_keys, key)
                push!(spin_pools, pool)
            end
        end
        @inbounds for key in stale_keys
            delete!(_spin_barrier_pools, key)
        end
    end
    @inbounds for pool in channel_pools
        _shutdown_persistent_foreach_pool!(pool)
    end
    @inbounds for pool in spin_pools
        _shutdown_spin_barrier_pool!(pool)
    end
    return nothing
end

function with_policy_context(f::Function)
    ctx = PolicyContext()
    scope_id = _policy_scope_id(ctx)
    Threads.atomic_add!(_solves_in_flight, 1)
    return Base.task_local_storage(_policy_context_tls_key, ctx) do
        try
            return f()
        finally
            ctx.solve_width_budget = 0
            Threads.atomic_sub!(_solves_in_flight, 1)
            _destroy_persistent_foreach_scope!(scope_id)
        end
    end
end
