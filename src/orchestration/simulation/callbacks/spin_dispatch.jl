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

@inline function _foreach_at_width(f::F, p, source::Symbol, num_items::Int, width::Int) where {F <: Function}
    if width > 1
        _callback_foreach(f, p, source, num_items, width)
    else
        @inbounds for i in 1:num_items
            f(i)
        end
    end
    return nothing
end

# `f(i)` for i in 1:num_items at the width `decision` gives, or, when the width
# model chose it (`decision.modeled`), at the width the site's trial hands out,
# timing each. Until the site has measured its per-item work every item times
# itself, so the model has something to go on. Every width runs each item once
# and the items do not depend on one another, so the results are the same at
# any width. Returns the width used.
@inline function _run_region!(f::F, p, source::Symbol, site::ParallelPolicy.RegionSite, decision,
        num_items::Int) where {F <: Function}
    work = site.work
    if decision.modeled
        trial = ParallelPolicy.width_trial!(site, num_items, decision.budget)
        width = ParallelPolicy.next_option(trial)::Int
        _solve_width_note_region!(p, source, num_items, trial.decision === nothing)
        started_ns = time_ns()
        _foreach_at_width(f, p, source, num_items, width)
        ParallelPolicy.record!(trial, width, (time_ns() - started_ns) * 1e-9)
        site.regions[width > 1 ? 2 : 1] += 1
        return width
    end
    width = decision.use_threads ? decision.allotment : 1
    measured = work === ParallelPolicy.NO_ITEM_WORK || ParallelPolicy.item_work_ready(work)
    _solve_width_note_region!(p, source, num_items, !measured)
    if measured
        _foreach_at_width(f, p, source, num_items, width)
    else
        item_ns = ParallelPolicy.item_ns_scratch!(work, num_items)
        _foreach_at_width(p, source, num_items, width) do i
            started_ns = time_ns()
            f(i)
            @inbounds item_ns[i] = Float64(time_ns() - started_ns)
        end
        ParallelPolicy.record_item_work!(work, num_items)
    end
    work === ParallelPolicy.NO_ITEM_WORK || (site.regions[width > 1 ? 2 : 1] += 1)
    return width
end

# The run's whole-solve search, or `nothing`: a callback region tells it what the
# step ran, so that only steps of the same kind are compared. `p` is `nothing`
# outside a run.
@inline function _solve_width_note_region!(p, source::Symbol, items::Int, trying::Bool=false)::Nothing
    (p !== nothing && hasproperty(p, :shared_buffers) && hasproperty(p.shared_buffers, :solve_width)) || return nothing
    t = p.shared_buffers.solve_width[]
    t === nothing || ParallelPolicy.note_region!(t::ParallelPolicy.SolveWidthTrial, source, items, trying)
    return nothing
end

# The site of callback `name` (`:thermal_callback` or `:density_callback`) for
# this run's regions (`NO_REGION_SITE` outside a run).
@inline function _region_site(p, name::Symbol)::ParallelPolicy.RegionSite
    field = name === :thermal_callback ? :thermal_region_site : :density_region_site
    (p !== nothing && hasproperty(p, :shared_buffers) && hasproperty(p.shared_buffers, field)) ||
        return ParallelPolicy.NO_REGION_SITE
    slot = getproperty(p.shared_buffers, field)
    slot[] === nothing && (slot[] = ParallelPolicy.RegionSite())
    return slot[]::ParallelPolicy.RegionSite
end
