# Whether this solve's spin-barrier arm is on. The arm covers the RHS's threaded
# regions; the callbacks' regions stay on the channel pool (see _callback_foreach).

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

# `f(i)` for i in 1:num_items on the callback's own channel pool, with the
# caller taking one share.
#
# Callbacks do not borrow the RHS's spin pool even when its arm is on. The spin
# workers poll only periodically for a request signaled while they are between
# RHS dispatches, and each poll round ends in a `yield()` that returned 11-13 ms
# later in a 12-thread process (8+8 laser-linked case): a two-item control tick
# cost about 14.5 ms there against 1.2-2.0 ms on the channel pool. The arm also
# toggles during a run, so a tick's serial-vs-pool trial would see a pool cost
# that depends on hidden state.
@inline function _callback_foreach(f::F, p, source::Symbol, num_items::Int, allotment::Int) where {F <: Function}
    return ParallelPolicy.threaded_foreach_persistent(f, source, num_items, allotment; caller_share=true)
end
