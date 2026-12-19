"""
    EDGGeodeticBoundaryCondition(condition, spacecraft_index, altitude_m)

Register a scalar continuous condition as the declared spacecraft's geodetic
EDG entry-interface surface. `condition` is called unchanged and must describe
that surface (a positive scaling is allowed). This declaration lets the observer
capture pre-effect heat at the original solver's event time, including a left
representable root. It does not add a root or alter callback direction/options.
Index and EI altitude are checked at initialization; event geometry must agree
within frame-transform roundoff. Generic callbacks need no registration to keep
their original behavior, but receive only raw sign-bracketed EDG crossings.
"""
struct EDGGeodeticBoundaryCondition{F}
    condition::F
    spacecraft_index::Int
    altitude_m::Float64
end
(c::EDGGeodeticBoundaryCondition)(u,t,i) = c.condition(u,t,i)

using ..SimulationModel.EDGServices: _edg_control_sat_state, _edg_control_pos_vel_mass

# The inputs of the boundary side, read as `_edg_heat_boundary_distance` reads them.
@inline function _edg_pos_vel(u, idx)
    pos, vel, _ = _edg_control_pos_vel_mass(_edg_control_sat_state(u, idx))
    return pos, vel
end

function _edg_observer_distance(u, p, t, idx)
    u = state_view(u, p)
    value = _edg_heat_boundary_distance(u, p, Float64(t), idx)
    isfinite(value) || throw(ArgumentError("EDG heat boundary distance must be finite."))
    return value
end
function _edg_observed_boundary_side(u, p, t, idx)
    u = state_view(u, p)
    d = _edg_observer_distance(u, p, t, idx)
    v = d == 0.0 ? _edg_heat_boundary_vertical_speed(u, p, Float64(t), idx) : 0.0
    return (inside=d == 0.0 ? v <= 0.0 : d < 0.0,
            at_boundary=d == 0.0, vertical_speed=v)
end
function _edg_validate_boundary_condition(c::EDGGeodeticBoundaryCondition, p, num_sats)
    1 <= c.spacecraft_index <= num_sats || throw(ArgumentError("EDG boundary spacecraft index is out of range."))
    c.altitude_m == 1e3 * Float64(p.args.environment_model.EI) ||
        throw(ArgumentError("Registered EDG geodetic boundary must equal the configured EI altitude in metres."))
    return nothing
end
function _edg_registered_boundary_side(c::EDGGeodeticBoundaryCondition, u, p, t)
    u = state_view(u, p)
    idx = c.spacecraft_index
    distance = _edg_observer_distance(u, p, t, idx)
    position = CallbackServices._state_position_ii(u, idx)
    roundoff = 64eps(Float64) * max(1.0, norm(position), abs(p.args.environment_model.planet.Rp_e))
    abs(distance) <= roundoff || throw(ArgumentError("Registered callback event is not on the declared EDG geodetic boundary."))
    v = _edg_heat_boundary_vertical_speed(u, p, Float64(t), idx)
    return v == 0.0 ? nothing : v < 0.0
end
function _edg_reconcile_observed_heat!(u, integrator, root_t, observed_t, idx, inside)
    u = state_view(u, integrator.p)
    _edg_reconcile_heat_boundary!(integrator.p.args, u, idx, inside;
        event=true, crossing_time_s=Float64(root_t), observed_at_s=Float64(observed_t))
    return nothing
end

# The states at the `times` of one accepted step, the last being the step's end.
# Dense output is interpolated into buffers that the observer keeps across steps:
# an allocating evaluation per node per step is most of what the observer
# allocates, and no node outlives the call. The observer holds the buffers as
# `Any` so its closures do not carry the state type; they are asserted back here,
# so the nodes have one concrete type for the code that reads them.
function _interpolated_nodes!(held::Base.RefValue{Any}, integrator, times, now)
    U = typeof(integrator.u)
    buffers = held[]
    if !(buffers isa Vector{U}) || length(buffers) != length(times) || size(buffers[1]) != size(integrator.u)
        held[] = [similar(integrator.u) for _ in times]
    end
    buffers = held[]::Vector{U}
    for (k, t) in enumerate(times)
        t == now ? copyto!(buffers[k], integrator.u) : integrator(buffers[k], t)
    end
    return buffers
end

# Copy of `u` in a buffer kept in `held` (a `Ref{Any}`, so the observer's closures
# do not carry the state type), asserted back to its concrete type here.
function _copy_into!(held::Base.RefValue{Any}, u)
    U = typeof(u)
    buffer = held[]
    (buffer isa U && size(buffer) == size(u)) || (held[] = similar(u))
    return copyto!(held[]::U, u)
end

# Observe passage heat without adding a continuous root that can consume an
# existing drag, termination, or user callback. The original callback set still
# owns root location and simultaneous-effect priority.
function _edg_observe_heat_callbacks(callbacks::CallbackSet, num_sats::Int)
    processed_t = Ref(-Inf)
    initializing = Ref(true)
    remaining_initializers = Ref(0)
    # A plain count, so the closures below do not embed the callback types.
    num_callbacks = length(callbacks.continuous_callbacks) + length(callbacks.discrete_callbacks)
    # A declared event can be a left-representable root. Preserve its identity
    # across later effects at the exact same time and unchanged position only.
    declared_events = Any[nothing for _ in 1:num_sats]
    node_buffers = Ref{Any}(nothing)
    # What an effect's wrapper keeps from before the effect, shared by all the
    # wrappers (a run's effects do not overlap); an effect that runs another
    # wrapped effect gets fresh copies, since `busy` is set.
    snapshot_buffer = Ref{Any}(nothing)
    sides_buffer = Vector{Union{Nothing,Bool}}(nothing, num_sats)
    busy = Ref(false)
    function effect_side!(u, p, t, idx)
        u = state_view(u, p)
        event = declared_events[idx]
        if event !== nothing
            position = CallbackServices._state_position_ii(u, idx)
            if Float64(t) == event.time && position == event.position
                v = _edg_heat_boundary_vertical_speed(u, p, Float64(t), idx)
                inside = v == 0.0 ? event.inside : v < 0.0
                declared_events[idx] = merge(event, (; inside))
                return inside
            end
            declared_events[idx] = nothing
        end
        return _edg_observed_boundary_side(u, p, t, idx).inside
    end
    # `wrap_initialize` records the initial sides after every wrapped
    # initializer, which is callbacks x spacecraft side evaluations at solve
    # start. The side is a pure function of a spacecraft's position, velocity and
    # the time (see `pre_effect_sides`), so it is kept with those inputs and
    # recomputed only when one of them differs. Held as `Any` so the closures do
    # not carry the types; cleared by `initialize_observer!`, since a new solve
    # may bring different run parameters.
    initial_side_memo = Any[nothing for _ in 1:num_sats]
    function initial_side(u, t, p, idx)
        position, velocity = _edg_pos_vel(u, idx)
        memo = initial_side_memo[idx]
        if memo !== nothing && memo.t == t && memo.position == position && memo.velocity == velocity
            return memo.inside
        end
        initial = _edg_observed_boundary_side(u, p, t, idx)
        # Preserve the reviewed startup convention for a supplied EI state:
        # transform-level altitude residue uses normal velocity to choose
        # its initial side. This never captures heat or resets a plan, and
        # the band is not used for subsequent generic event crossings.
        roundoff = 64eps(Float64) * max(1.0, norm(position), abs(p.args.environment_model.planet.Rp_e))
        distance = _edg_observer_distance(u, p, t, idx)
        inside = abs(distance) <= roundoff ?
            _edg_heat_boundary_vertical_speed(u, p, Float64(t), idx) <= 0.0 : initial.inside
        initial_side_memo[idx] = (; t, position, velocity, inside)
        return inside
    end
    function record_initial_side!(u, t, integrator)
        u = state_view(u, integrator.p)
        # Collected once per call, not per spacecraft: it walks every control and
        # guidance model, so per spacecraft it cost num_sats^2 at solve start.
        states = _edg_heat_states(integrator.p.args)
        for idx in 1:num_sats
            initial_inside = initial_side(u, t, integrator.p, idx)
            for state in states
                # This records the initial side, without inventing an entry or
                # altering a guidance plan already constructed at solve start.
                state.heat_boundary_inside[idx] = initial_inside
            end
        end
        return nothing
    end
    function initialize_observer!(u,t,integrator)
        u = state_view(u, integrator.p)
        processed_t[] = Float64(t)
        fill!(declared_events, nothing)
        fill!(initial_side_memo, nothing)
        initializing[] = true
        remaining_initializers[] = num_callbacks
        record_initial_side!(u,t,integrator)
        remaining_initializers[] == 0 && (initializing[] = false)
        return nothing
    end
    function observe!(integrator)
        now = Float64(integrator.t)
        now <= processed_t[] && return nothing
        for idx in 1:num_sats
            event = declared_events[idx]
            event !== nothing && event.time != now && (declared_events[idx] = nothing)
        end
        lo = max(Float64(integrator.tprev), processed_t[])
        if !isfinite(lo) || now <= lo
            initialize_observer!(state_view(integrator), now, integrator)
            return nothing
        end
        # Ten subintervals are a bounded dense-output scan, not a guarantee for
        # arbitrarily short excursions between nodes. Resolve every detected
        # crossing, including an entry and exit within the same accepted step.
        times = range(lo, now; length=11)
        # One dense-output evaluation per node serves every spacecraft; the
        # interpolant is a pure function of the time, so this is value-identical
        # to evaluating it inside the spacecraft loop.
        nodes = _interpolated_nodes!(node_buffers, integrator, times, now)
        node_views = [state_view(u, integrator.p) for u in nodes]
        for idx in 1:num_sats
            # A spacecraft clear of the boundary at every node has no sign
            # change or zero to find, so the body below would do nothing. A loop,
            # not `all` with a closure: the closure copies `env` to the heap.
            clear = true
            for u in node_views
                _edg_clears_heat_boundary(_edg_pos_vel(u, idx)[1], integrator.p) || (clear = false; break)
            end
            clear && continue
            left = first(times)
            left_u = first(nodes)
            # Already processed effects are reconciled by their wrappers.
            # Re-reading the raw left side would undo a registered left root
            # or replay the pre-mutation interpolation as a second transition.
            fl = _edg_observer_distance(left_u, integrator.p, left, idx)
            for (right, right_u) in Iterators.drop(zip(times, nodes), 1)
                fr = _edg_observer_distance(right_u, integrator.p, right, idx)
                crossed = (fl < 0.0 && fr >= 0.0) || (fl > 0.0 && fr <= 0.0) ||
                    (fl == 0.0 && fr != 0.0)
                if crossed
                    l, r, fleft = left, right, fl
                    root = if fl == 0.0
                        left
                    elseif fr == 0.0
                        right
                    else
                        for _ in 1:64
                            mid = l + (r-l)/2
                            (mid == l || mid == r) && break
                            fm = _edg_observer_distance(integrator(mid), integrator.p, mid, idx)
                            if fm == 0.0
                                l = r = mid
                                break
                            elseif signbit(fm) == signbit(fleft)
                                l, fleft = mid, fm
                            else
                                r = mid
                            end
                        end
                        l + (r-l)/2
                    end
                    root_u = root == now ? state_view(integrator) : integrator(root)
                    root_side = _edg_observed_boundary_side(root_u, integrator.p, root, idx)
                    # An exact tangent is not a crossing. A later nonzero
                    # sampled sign resolves whether a boundary was traversed.
                    if fr != 0.0 || root_side.vertical_speed != 0.0
                        inside = fr == 0.0 ? root_side.inside : fr < 0.0
                        _edg_reconcile_observed_heat!(root_u, integrator, root, now, idx, inside)
                    end
                end
                left, fl = right, fr
            end
        end
        processed_t[] = now
        return nothing
    end
    # The side of a spacecraft is a pure function of its inertial position and
    # velocity and of the time, unless a declared event is pending for it (then
    # `effect_side!` also maintains that event). A spacecraft whose position and
    # velocity an effect leaves untouched therefore has the same side before and
    # after it, and `observe_mutated_side!` would skip it. `snapshot` is the
    # pre-effect state; the pre-effect side is computed from it only for a
    # spacecraft the effect changed. Spacecraft with a pending declared event
    # take the original path through `before_sides`, evaluated before the effect.
    function pre_effect_sides(integrator, sides)
        fill!(sides, nothing)
        u = state_view(integrator)
        for idx in 1:num_sats
            declared_events[idx] === nothing && continue
            sides[idx] = effect_side!(u, integrator.p, integrator.t, idx)
        end
        return sides
    end
    function observe_mutated_side!(integrator, before_sides, snapshot, t_before)
        if initializing[]
            record_initial_side!(state_view(integrator), integrator.t, integrator)
            return nothing
        end
        # The original effect may terminate or mutate u. Do not rescan its old
        # interpolation. Only reconcile a zero-time change of side using the
        # post-effect state; the original effect owns derivative invalidation.
        before_u = state_view(snapshot, integrator.p)
        for idx in 1:num_sats
            before = before_sides[idx]
            if before === nothing
                integrator.t == t_before &&
                    _edg_pos_vel(state_view(integrator), idx) == _edg_pos_vel(before_u, idx) && continue
                before = effect_side!(before_u, integrator.p, t_before, idx)
            end
            inside = effect_side!(state_view(integrator), integrator.p, integrator.t, idx)
            # A no-op or a velocity-only mutation away from a declared/zero
            # boundary must not invent a side change.
            inside == before && continue
            _edg_reconcile_observed_heat!(state_view(integrator), integrator, integrator.t, integrator.t, idx, inside)
        end
        return nothing
    end
    wrap_effect(::Nothing, marker=nothing) = nothing
    function wrap_effect(effect!, marker=nothing)
        return function (integrator, args...)
            observe!(integrator)
            tagged_side = marker === nothing || initializing[] ? nothing :
                _edg_registered_boundary_side(marker, state_view(integrator), integrator.p, integrator.t)
            if tagged_side !== nothing
                _edg_reconcile_observed_heat!(state_view(integrator), integrator, integrator.t,
                    integrator.t, marker.spacecraft_index, tagged_side)
                declared_events[marker.spacecraft_index] = (time=Float64(integrator.t),
                    position=copy(CallbackServices._state_position_ii(state_view(integrator), marker.spacecraft_index)),
                    inside=tagged_side)
            end
            reuse = !busy[]
            before_sides = pre_effect_sides(integrator,
                reuse ? sides_buffer : Vector{Union{Nothing,Bool}}(nothing, num_sats))
            snapshot = reuse ? _copy_into!(snapshot_buffer, integrator.u) : copy(integrator.u)
            t_before = integrator.t
            busy[] = true
            try
                result = effect!(integrator, args...)
                observe_mutated_side!(integrator, before_sides, snapshot, t_before)
                return result
            finally
                reuse && (busy[] = false)
            end
        end
    end
    function wrap_initialize(callback, first_callback)
        return function (cb,u,t,i)
            first_callback && initialize_observer!(u,t,i)
            callback.condition isa EDGGeodeticBoundaryCondition &&
                _edg_validate_boundary_condition(callback.condition, i.p, num_sats)
            # Lifecycle hooks belong to the original callback. SavingCallback and
            # user-defined hooks inspect or mutate fields of their own affect
            # object; the observer's effect closure is not that object.
            result = callback.initialize(callback,u,t,i)
            # Initializers can mutate u or invoke their callback's effect.
            # All such changes still define the initial side, not a passage.
            record_initial_side!(i.u,t,i)
            remaining_initializers[] -= 1
            remaining_initializers[] == 0 && (initializing[] = false)
            return result
        end
    end
    wrap_finalize(callback) = (cb,u,t,i) -> callback.finalize(callback,u,t,i)
    function wrap_callback(callback::ContinuousCallback, first_callback)
        options = (; (name => getfield(callback, name) for name in fieldnames(typeof(callback))
            if name ∉ (:condition, :affect!, :affect_neg!, :initialize, :finalize))...)
        initialize = wrap_initialize(callback, first_callback)
        marker = callback.condition isa EDGGeodeticBoundaryCondition ? callback.condition : nothing
        return ContinuousCallback(callback.condition, wrap_effect(callback.affect!, marker),
            wrap_effect(callback.affect_neg!, marker); initialize=initialize, finalize=wrap_finalize(callback), options...)
    end
    function wrap_callback(callback::VectorContinuousCallback, first_callback)
        options = (; (name => getfield(callback, name) for name in fieldnames(typeof(callback))
            if name ∉ (:condition, :affect!, :len, :initialize, :finalize))...)
        initialize = wrap_initialize(callback, first_callback)
        return VectorContinuousCallback(callback.condition, wrap_effect(callback.affect!),
            callback.len; initialize=initialize, finalize=wrap_finalize(callback), options...)
    end
    function wrap_callback(callback::DiscreteCallback, first_callback)
        options = (; (name => getfield(callback, name) for name in fieldnames(typeof(callback))
            if name ∉ (:condition, :affect!, :initialize, :finalize))...)
        return DiscreteCallback(callback.condition, wrap_effect(callback.affect!);
            initialize=wrap_initialize(callback, first_callback), finalize=wrap_finalize(callback), options...)
    end
    continuous = map(enumerate(callbacks.continuous_callbacks)) do (idx, callback)
        wrap_callback(callback, idx == 1)
    end
    initialize = isempty(continuous) ? ((cb,u,t,i) -> initialize_observer!(u,t,i)) :
        ((cb,u,t,i) -> nothing)
    function observe_without_derivative_change!(integrator)
        observe!(integrator)
        # This observer changes only EDG bookkeeping, not u or force inputs.
        # Pre/post-effect wrappers never clear the original effect's decision.
        DiffEqBase.derivative_discontinuity!(integrator, false)
        return nothing
    end
    discrete = map(cb -> wrap_callback(cb, false), callbacks.discrete_callbacks)
    observer = DiscreteCallback((u,t,i) -> true, observe_without_derivative_change!;
        initialize=initialize, save_positions=(false,false))
    return _callback_set((continuous, observer, discrete))
end
