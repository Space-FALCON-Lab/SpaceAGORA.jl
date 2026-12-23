# Scheduler resolution for the inner dispatch primitives.
#
# `SPACEAGORA_PARALLEL_POLICY_INNER_SCHEDULER` used to be the only input here:
# every dispatch read it from ENV, and the `scheduler` field that RHS execution
# plans already carried was dead. That made the static/dynamic choice a profile
# constant rather than a routed decision -- the deleted R5 profile declared `dynamic`, so it paid
# an atomic RMW per chunk on work items that are uniform by construction (the
# harmonics pre-pass slices, the flat effector queue), and the pre-solve
# calibration sweep could not discover that `static` was faster because it held
# the scheduler fixed while sweeping allotment.
#
# Callers now pass the plan's own scheduler. `:auto` (and any unrecognised
# value) falls back to the env var, which is what every non-plan caller and the
# heuristic routes still do -- so behaviour is unchanged wherever a plan does
# not express a preference.
@inline function _resolve_scheduler(scheduler::Symbol)::Symbol
    (scheduler === :static || scheduler === :dynamic) && return scheduler
    return inner_scheduler_mode()
end

@inline function _resolve_chunk(chunk::Int)::Int
    return chunk > 0 ? chunk : inner_dynamic_chunk_size()
end

# The spawning branches live in their own functions, called through an inference
# barrier: `f` carries the run's full configuration type, and a one-thread
# campaign worker would otherwise spend seconds inferring task closures it never
# runs. The dynamic call is negligible next to spawning tasks.
function _threaded_foreach_spawn(num_items::Int, workers::Int, f::F, scheduler::Symbol, chunk::Int) where {F <: Function}
    if _resolve_scheduler(scheduler) == :dynamic
        chunk_size = _resolve_chunk(chunk)
        next_index = Threads.Atomic{Int}(1)
        Threads.@sync for _ in 1:workers
            Threads.@spawn begin
                @inbounds while true
                    start_idx = Threads.atomic_add!(next_index, chunk_size)
                    start_idx > num_items && break
                    stop_idx = min(num_items, start_idx + chunk_size - 1)
                    for idx in start_idx:stop_idx
                        f(idx)
                    end
                end
            end
        end
    else
        Threads.@sync for worker_id in 1:workers
            Threads.@spawn begin
                @inbounds for idx in worker_id:workers:num_items
                    f(idx)
                end
            end
        end
    end
    return nothing
end

function threaded_foreach(
    num_items::Int,
    allotment::Int,
    f::F;
    scheduler::Symbol=:auto,
    chunk::Int=0,
) where {F <: Function}
    num_items <= 0 && return nothing
    workers = _thread_worker_count(num_items, allotment)
    if workers <= 1 || Threads.nthreads() <= 1
        @inbounds for idx in 1:num_items
            f(idx)
        end
        return nothing
    end
    Base.inferencebarrier(_threaded_foreach_spawn)(num_items, workers, f, scheduler, chunk)
    return nothing
end

function threaded_foreach(
    f::F,
    num_items::Int,
    allotment::Int;
    scheduler::Symbol=:auto,
    chunk::Int=0,
) where {F <: Function}
    return threaded_foreach(num_items, allotment, f; scheduler=scheduler, chunk=chunk)
end

@inline callback_persistent_workers_enabled()::Bool = parse_bool_env("SPACEAGORA_CALLBACK_PERSISTENT_WORKERS", true)

@inline function _persistent_pool_key(source::Symbol)::Tuple{UInt, Symbol}
    return (_active_policy_scope_id(), source)
end

function _persistent_pool_for(source::Symbol)::_PersistentForeachPool
    # Pools live as long as their scope, but the budget or the solves in flight
    # can change meanwhile: a pool is reused only under the pinning it was made for.
    first_thread = _pool_pin_first_thread()
    key = (_persistent_pool_key(source)..., first_thread)
    lock(_persistent_foreach_lock) do
        return get!(_persistent_foreach_pools, key) do
            _create_persistent_foreach_pool(_default_thread_pool_size(), first_thread)
        end
    end
end

# The calling task's own share of a `caller_share` dispatch: slot 1 of `workers`.
function _run_caller_share!(f::F, num_items::Int, workers::Int, scheduler::Symbol, chunk::Int, next_index) where {F <: Function}
    if scheduler == :dynamic
        @inbounds while true
            start_idx = Threads.atomic_add!(next_index, chunk)
            start_idx > num_items && break
            for idx in start_idx:min(num_items, start_idx + chunk - 1)
                f(idx)
            end
        end
    else
        @inbounds for idx in 1:workers:num_items
            f(idx)
        end
    end
    return nothing
end

# `caller_share` makes the calling task slot 1 and sends requests only to pool
# tasks 2..workers. Measured with two ~1 ms guidance items at `-t 8`, the two
# pool tasks nearly always ran back to back on one OS thread because the second
# thread had not woken in time; the caller is already awake, so it takes one
# share instead of idling on `done_channel`. The partition is unchanged (slot k
# runs k:workers:num_items). A caller that already holds `run_lock` (an item
# that dispatches on the same pool) runs everything serially: queueing a second
# round would mis-count `done_channel`. Only `_callback_foreach` turns it on;
# the RHS regions were not measured with it and keep the old dispatch.
function _threaded_foreach_persistent!(
    pool::_PersistentForeachPool,
    num_items::Int,
    workers::Int,
    f::F;
    scheduler::Symbol=:auto,
    chunk::Int=0,
    caller_share::Bool=false,
) where {F <: Function}
    if caller_share && Base.islocked(pool.run_lock) && pool.run_lock.locked_by === current_task()
        @inbounds for idx in 1:num_items
            f(idx)
        end
        return nothing
    end
    resolved_scheduler = _resolve_scheduler(scheduler)
    resolved_chunk = resolved_scheduler == :dynamic ? _resolve_chunk(chunk) : 1
    next_index = Threads.Atomic{Int}(1)
    first_worker = caller_share ? 2 : 1
    lock(pool.run_lock) do
        @inbounds for worker_id in first_worker:workers
            put!(
                pool.request_channels[worker_id],
                (
                    num_items=num_items,
                    active_workers=workers,
                    scheduler=resolved_scheduler,
                    chunk=resolved_chunk,
                    next_index=next_index,
                    f=f
                )
            )
        end
        first_error = nothing
        if caller_share
            try
                _run_caller_share!(f, num_items, workers, resolved_scheduler, resolved_chunk, next_index)
            catch err
                first_error = Base.CapturedException(err, catch_backtrace())
            end
        end
        # Never return while a worker may still be running `f`.
        @inbounds for _ in first_worker:workers
            captured = take!(pool.done_channel)
            if !(captured === nothing) && first_error === nothing
                first_error = captured
            end
        end
        if !(first_error === nothing)
            throw(first_error)
        end
    end
    return nothing
end

function threaded_foreach_persistent(
    source::Symbol,
    num_items::Int,
    allotment::Int,
    f::F;
    scheduler::Symbol=:auto,
    chunk::Int=0,
    caller_share::Bool=false,
) where {F <: Function}
    num_items <= 0 && return nothing
    workers = _thread_worker_count(num_items, allotment)
    if workers <= 1 || !callback_persistent_workers_enabled()
        return threaded_foreach(num_items, allotment, f; scheduler=scheduler, chunk=chunk)
    end
    pool = _persistent_pool_for(source)
    Base.inferencebarrier(_threaded_foreach_persistent!)(
        pool, num_items, workers, f; scheduler=scheduler, chunk=chunk, caller_share=caller_share
    )
    return nothing
end

function threaded_foreach_persistent(
    f::F,
    source::Symbol,
    num_items::Int,
    allotment::Int;
    scheduler::Symbol=:auto,
    chunk::Int=0,
    caller_share::Bool=false,
) where {F <: Function}
    return threaded_foreach_persistent(
        source, num_items, allotment, f; scheduler=scheduler, chunk=chunk, caller_share=caller_share
    )
end

function _persistent_worker_pool_for(source::Symbol)::_PersistentForeachPool
    # Pools live as long as their scope, but the budget or the solves in flight
    # can change meanwhile: a pool is reused only under the pinning it was made for.
    first_thread = _pool_pin_first_thread()
    key = (_persistent_pool_key(source)..., first_thread)
    lock(_persistent_foreach_lock) do
        return get!(_persistent_foreach_worker_pools, key) do
            _create_persistent_foreach_worker_pool(_default_thread_pool_size(), first_thread)
        end
    end
end

function threaded_foreach_worker_persistent(
    source::Symbol,
    num_items::Int,
    allotment::Int,
    f::F;
    scheduler::Symbol=:auto,
    chunk::Int=0,
) where {F <: Function}
    num_items <= 0 && return nothing
    workers = _thread_worker_count(num_items, allotment)
    if workers <= 1 || !callback_persistent_workers_enabled()
        return threaded_foreach_worker(num_items, allotment, f; scheduler=scheduler, chunk=chunk)
    end
    pool = _persistent_worker_pool_for(source)
    Base.inferencebarrier(_threaded_foreach_persistent!)(
        pool, num_items, workers, f; scheduler=scheduler, chunk=chunk
    )
    return nothing
end

function threaded_foreach_worker_persistent(
    f::F,
    source::Symbol,
    num_items::Int,
    allotment::Int;
    scheduler::Symbol=:auto,
    chunk::Int=0,
) where {F <: Function}
    return threaded_foreach_worker_persistent(
        source, num_items, allotment, f; scheduler=scheduler, chunk=chunk
    )
end

# Spin-barrier variant: workers spin-poll an atomic generation counter instead of
# sleeping on a Channel. Dispatch overhead is ~10-50 ns vs ~1-5 µs for channels,
# allowing the RHS regions to scale to 32-128+ threads.
#
# SPACEAGORA_HARMONICS_BATCH_SPIN_BARRIER (the name predates the arm covering
# every RHS region): `1`/`on` forces all RHS regions onto this pool, `0`/`off`
# forces them onto the channel pool, `auto` (the default) lets each solve measure
# both and keep the faster (SpinBarrierTuner, dynamics_rhs.jl). The spinners occupy every thread
# between calls, so the barrier pays only when each call has enough work per
# worker; measured on TRX50 at 32 threads it made 64 spacecraft 9x slower and
# 1024 spacecraft 10-21% faster.
function harmonics_batch_spin_barrier_mode()::Symbol
    raw = lowercase(strip(get(ENV, "SPACEAGORA_HARMONICS_BATCH_SPIN_BARRIER", "auto")))
    raw == "auto" && return :auto
    return parse_bool_env("SPACEAGORA_HARMONICS_BATCH_SPIN_BARRIER", false) ? :on : :off
end

# Forced on only. Under `auto` the pre-solve paths (calibration candidates)
# run with the barrier off, which is the arm every auto solve starts in.
@inline harmonics_batch_spin_barrier_enabled()::Bool =
    harmonics_batch_spin_barrier_mode() === :on

# Multi-threaded part of threaded_foreach_worker_spin, behind an inference barrier for
# the reason given at _threaded_foreach_spawn.
function _threaded_foreach_worker_spin_dispatch(source::Symbol, num_items::Int, allotment::Int, workers::Int, f::F, scheduler::Symbol, chunk::Int) where {F <: Function}
    # Forced on with several solves in flight cannot run safely (see
    # spin_barrier_allowed). `auto` never reaches here in that state.
    spin_barrier_allowed() || error(
        "SPACEAGORA_HARMONICS_BATCH_SPIN_BARRIER is forced on, but $(_solves_in_flight[]) " *
        "solves are running in this process. The spin barrier pins a spinner on nearly " *
        "every thread and hangs when solves overlap. Set it to `auto` or `off`.")
    # A pool released between the lookup and the dispatch (release_spin_barrier_pool!)
    # refuses the round; take the fresh one.
    while true
        pool = _spin_barrier_pool_for(source)
        # Another scope's pool is alive: channel pool, same slices.
        pool === nothing && return threaded_foreach_worker_persistent(source, num_items, allotment, f; scheduler=scheduler, chunk=chunk)
        _spin_barrier_dispatch!(pool, num_items, workers, f) && return nothing
    end
end

# `scheduler`/`chunk` are accepted and ignored: the spin barrier partitions its
# range statically by construction, so there is no dynamic variant to select.
# They exist only so this and threaded_foreach_worker_persistent stay
# interchangeable through _rhs_foreach_worker.
function threaded_foreach_worker_spin(
    source::Symbol,
    num_items::Int,
    allotment::Int,
    f::F;
    scheduler::Symbol=:auto,
    chunk::Int=0,
) where {F <: Function}
    num_items <= 0 && return nothing
    workers = _thread_worker_count(num_items, allotment)
    if workers <= 1
        @inbounds for idx in 1:num_items
            f(1, idx)
        end
        return nothing
    end
    Base.inferencebarrier(_threaded_foreach_worker_spin_dispatch)(source, num_items, allotment, workers, f, scheduler, chunk)
    return nothing
end

# Stop and drop the current scope's spin pool for `source`, so its spinners stop
# occupying threads once a solve has chosen not to use it. The next dispatch
# creates a new pool.
function release_spin_barrier_pool!(source::Symbol)::Nothing
    key = _persistent_pool_key(source)
    pool = lock(_spin_barrier_lock) do
        p = get(_spin_barrier_pools, key, nothing)
        p === nothing || delete!(_spin_barrier_pools, key)
        p
    end
    pool === nothing && return nothing
    lock(pool.run_lock) do
        _shutdown_spin_barrier_pool!(pool)
    end
    return nothing
end

function threaded_foreach_worker_spin(
    f::F,
    source::Symbol,
    num_items::Int,
    allotment::Int;
    scheduler::Symbol=:auto,
    chunk::Int=0,
) where {F <: Function}
    return threaded_foreach_worker_spin(
        source, num_items, allotment, f; scheduler=scheduler, chunk=chunk
    )
end

@inline function _thread_worker_count(num_items::Int, allotment::Int)::Int
    num_items <= 0 && return 1
    budget = effective_inner_thread_budget()
    workers = min(num_items, max(1, allotment), budget)
    if workers <= 1 || Threads.nthreads() <= 1
        return 1
    end
    return workers
end

@inline function thread_worker_count(num_items::Int, allotment::Int)::Int
    return _thread_worker_count(num_items, allotment)
end

function _threaded_foreach_worker_spawn(num_items::Int, workers::Int, f::F, scheduler::Symbol, chunk::Int) where {F <: Function}
    if _resolve_scheduler(scheduler) == :dynamic
        chunk_size = _resolve_chunk(chunk)
        next_index = Threads.Atomic{Int}(1)
        Threads.@sync for worker_id in 1:workers
            Threads.@spawn begin
                @inbounds while true
                    start_idx = Threads.atomic_add!(next_index, chunk_size)
                    start_idx > num_items && break
                    stop_idx = min(num_items, start_idx + chunk_size - 1)
                    for idx in start_idx:stop_idx
                        f(worker_id, idx)
                    end
                end
            end
        end
    else
        Threads.@sync for worker_id in 1:workers
            Threads.@spawn begin
                @inbounds for idx in worker_id:workers:num_items
                    f(worker_id, idx)
                end
            end
        end
    end
    return nothing
end

function threaded_foreach_worker(
    num_items::Int,
    allotment::Int,
    f::F;
    scheduler::Symbol=:auto,
    chunk::Int=0,
) where {F <: Function}
    num_items <= 0 && return nothing
    workers = _thread_worker_count(num_items, allotment)
    if workers <= 1
        @inbounds for idx in 1:num_items
            f(1, idx)
        end
        return nothing
    end
    Base.inferencebarrier(_threaded_foreach_worker_spawn)(num_items, workers, f, scheduler, chunk)
    return nothing
end

function threaded_foreach_worker(
    f::F,
    num_items::Int,
    allotment::Int;
    scheduler::Symbol=:auto,
    chunk::Int=0,
) where {F <: Function}
    return threaded_foreach_worker(num_items, allotment, f; scheduler=scheduler, chunk=chunk)
end

"""
    threaded_collect!(results, num_items, allotment, f)
    threaded_collect_persistent!(source, results, num_items, allotment, f)

Evaluate `f(idx)` for every item on the worker pool and store the value in
`results[idx]`. Nothing is accumulated on the workers: the caller sums
`results` in index order on one thread, so the arithmetic that touches the
total is the same as in the serial loop and the outcome does not depend on
the worker count, the scheduler, or which worker evaluated which item. Use
this instead of per-worker partial sums wherever the result feeds the
integrator.
"""
function threaded_collect!(results::AbstractVector, num_items::Int, allotment::Int, f::F) where {F <: Function}
    threaded_foreach_worker(num_items, allotment) do _, idx
        @inbounds results[idx] = f(idx)
        return nothing
    end
    return results
end

function threaded_collect_persistent!(source::Symbol, results::AbstractVector, num_items::Int, allotment::Int, f::F) where {F <: Function}
    threaded_foreach_worker_persistent(source, num_items, allotment) do _, idx
        @inbounds results[idx] = f(idx)
        return nothing
    end
    return results
end

# do-block orderings (the block is the first positional argument)
function threaded_collect!(f::F, results::AbstractVector, num_items::Int, allotment::Int) where {F <: Function}
    return threaded_collect!(results, num_items, allotment, f)
end

function threaded_collect_persistent!(f::F, source::Symbol, results::AbstractVector, num_items::Int, allotment::Int) where {F <: Function}
    return threaded_collect_persistent!(source, results, num_items, allotment, f)
end

function threaded_reduce(
    num_items::Int,
    allotment::Int,
    init::I,
    body!::B,
    combine!::C;
    scheduler::Symbol=:auto,
    chunk::Int=0,
) where {I <: Function, B <: Function, C <: Function}
    workers = _thread_worker_count(num_items, allotment)
    acc0 = init()
    if num_items <= 0
        return acc0
    end
    if workers <= 1
        @inbounds for idx in 1:num_items
            body!(acc0, idx)
        end
        return acc0
    end

    partials = Vector{typeof(acc0)}(undef, workers)
    partials[1] = acc0
    if _resolve_scheduler(scheduler) == :dynamic
        chunk_size = _resolve_chunk(chunk)
        next_index = Threads.Atomic{Int}(1)
        Threads.@sync for worker_id in 1:workers
            Threads.@spawn begin
                local_acc = worker_id == 1 ? partials[1] : init()
                @inbounds while true
                    start_idx = Threads.atomic_add!(next_index, chunk_size)
                    start_idx > num_items && break
                    stop_idx = min(num_items, start_idx + chunk_size - 1)
                    for idx in start_idx:stop_idx
                        body!(local_acc, idx)
                    end
                end
                partials[worker_id] = local_acc
            end
        end
    else
        Threads.@sync for worker_id in 1:workers
            Threads.@spawn begin
                local_acc = worker_id == 1 ? partials[1] : init()
                @inbounds for idx in worker_id:workers:num_items
                    body!(local_acc, idx)
                end
                partials[worker_id] = local_acc
            end
        end
    end

    result = partials[1]
    @inbounds for worker_id in 2:workers
        combine!(result, partials[worker_id])
    end
    return result
end
