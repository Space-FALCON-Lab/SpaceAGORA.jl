# Whether this solve's spin-barrier arm is on, and the dispatch of the threaded
# regions the solve's callbacks open. The arm covers every threaded region of the
# solve, not only the RHS's: with the callbacks on the channel pool, a solve at
# a narrow width inside a large process paid the channel wake-ups on every
# callback tick (0.86-0.96 s against 0.75 s measured, 4096 spacecraft at 16 of
# 64 threads).

# Forced by the env switch, or under `auto` the arm the solve's SpinBarrierTuner
# has this call on. Outside a solve (no tuner) `auto` is off, the arm every auto
# solve starts in.
@inline function _spin_barrier_active(p, env::RhsPlanEnvConfig)::Bool
    mode = env.harmonics_batch_spin_barrier
    mode === :on && return true
    mode === :auto || return false
    ParallelPolicy.spin_barrier_allowed() || return false
    (p !== nothing && hasproperty(p, :shared_buffers)) || return false
    sb = p.shared_buffers
    hasproperty(sb, :spin_barrier_tuner) || return false
    return sb.spin_barrier_tuner.on
end

# Callback regions run between steps on the coordinator thread, never inside
# another region, so a spin dispatch from here cannot meet the pool's run lock
# held by an enclosing dispatch. Several solves in flight fall back to the
# channel pool instead of erroring: a forced-on switch has no say over a region
# the RHS never opened.
@inline function _callback_spin_active(p)::Bool
    ParallelPolicy.spin_barrier_allowed() || return false
    env = p.shared_buffers.rhs_env_config[]
    return env !== nothing && _spin_barrier_active(p, env)
end

# `f(i)` for i in 1:num_items, on the spin pool (the RHS's pool, same key) when
# the arm is on, else on the callback's own channel pool.
#
# A spin dispatch sets the pool's width to the workers it signals, and the
# workers above it park after 64 polls; the RHS's next dispatch, at its own
# width, wakes them again through a condition variable. A tick of two heavy
# spacecraft on a pool of 31 workers would park 30 of them every step and cost
# the RHS their wake-ups (about 4 us a worker, measured at 8 threads: 175 us
# against 155 us for the seven RHS dispatches of a step). So a callback that has
# fewer items than the pool is wide pads its dispatch to the pool's width with
# no-op items: static slicing gives item `i` to worker `i`, the extra workers
# have nothing to do and stay awake.
@inline function _callback_foreach(f::F, p, source::Symbol, num_items::Int, allotment::Int) where {F <: Function}
    if _callback_spin_active(p)
        padded = max(num_items, _spin_pool_slots(:rhs_harmonics_batch))
        return ParallelPolicy.threaded_foreach_worker_spin(
            (_, i) -> i <= num_items && f(i), :rhs_harmonics_batch, padded, max(allotment, padded))
    end
    return ParallelPolicy.threaded_foreach_persistent(f, source, num_items, allotment; caller_share=true)
end

# The slots (pool workers and the coordinator) the pool's latest dispatch used;
# 1 when no pool of this scope exists.
@inline function _spin_pool_slots(source::Symbol)::Int
    pool = ParallelPolicy._spin_barrier_pool_for(source)
    return pool === nothing ? 1 : pool.width[] + 1
end
