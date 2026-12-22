# Scheduled state anchors.
#
# At given elapsed times a satellite's inertial position and velocity are
# replaced by supplied values: a reconstructed trajectory, a navigation
# solution, a checkpoint from another run. Between anchors the propagation is
# the engine's own. The telemetry regression uses this to re-anchor the Odyssey
# aerobraking replay to the NAV reconstruction after each of the mission's trim
# burns, so that a 340-orbit comparison is a sequence of short open-loop
# segments rather than one chaotic arc (see the manifest's state_anchors block).
#
# Each anchor is a tstop, so the solver lands on it exactly; the affect
# overwrites the state and reports how far the propagated state was from the
# anchor, which is the open-loop drift of the segment just ended.

using ..HookDeprecation: _renamed_field_warning, _renamed_keyword, _NOT_PASSED

"""
    StateAnchor(elapsed_s, spacecraft_index, state; orbit_count=nothing)

A scheduled state anchor: at `elapsed_s` seconds after the initial time,
spacecraft `spacecraft_index`'s inertial position and velocity are replaced by `state`
(six components: position in m, velocity in m/s, in the run's planet-centred
inertial axes). With `orbit_count` given, the satellite's orbit counter is set
to it as well: the value the counter holds between the apoapsis the anchored
trajectory has just passed and the next one (the counter starts at 1 and
increments at every apoapsis). That keeps orbit-keyed logic such as the
campaign burn replay aligned with the anchored trajectory when the propagated
one had drifted across an apoapsis crossing. Build the callback with
[`get_state_anchor_callback`](@ref).

`sat_idx`, the old name of the `spacecraft_index` property, still works with a
deprecation warning until SpaceAGORA 1.0.
"""
struct StateAnchor
    elapsed_s::Float64
    spacecraft_index::Int
    pos_ii_m::SVector{3, Float64}
    vel_ii_mps::SVector{3, Float64}
    orbit_count::Union{Nothing, Int}
end

function StateAnchor(elapsed_s::Real, spacecraft_index::Integer, state::AbstractVector{<:Real}; orbit_count::Union{Nothing, Integer}=nothing)
    length(state) == 6 || throw(ArgumentError("StateAnchor state must have six components (position m, velocity m/s); got $(length(state))."))
    isfinite(elapsed_s) || throw(ArgumentError("StateAnchor elapsed_s must be finite; got $elapsed_s."))
    all(isfinite, state) || throw(ArgumentError("StateAnchor state must be finite."))
    spacecraft_index >= 1 || throw(ArgumentError("StateAnchor spacecraft_index must be >= 1; got $spacecraft_index."))
    orbit_count === nothing || orbit_count >= 1 || throw(ArgumentError("StateAnchor orbit_count must be >= 1; got $orbit_count."))
    return StateAnchor(
        Float64(elapsed_s),
        Int(spacecraft_index),
        SVector{3, Float64}(state[1], state[2], state[3]),
        SVector{3, Float64}(state[4], state[5], state[6]),
        orbit_count === nothing ? nothing : Int(orbit_count),
    )
end
# The deprecated name forwards as a property.
@inline Base.getproperty(a::StateAnchor, name::Symbol) =
    getfield(a, name === :sat_idx ? _renamed_field_warning(StateAnchor, :sat_idx, :spacecraft_index) : name)

const _STATE_ANCHOR_TIME_TOL_S = 1.0e-6

# The staged density callback runs before the extra callbacks and records an
# atmosphere sample for the pre-anchor state at this same time; the buffered
# and freeze-per-step readers would hand that sample to the next RHS
# evaluation. Clearing the sample times makes every reader resample at the
# anchored position (see _buffered_atmosphere_valid).
@inline function _invalidate_environment_samples!(p, sat_idx::Int)::Nothing
    buffers = p.shared_buffers
    if hasproperty(buffers, :density_sample_t) && sat_idx <= length(buffers.density_sample_t)
        buffers.density_sample_t[sat_idx] = NaN
    end
    if hasproperty(buffers, :in_atmosphere_sample_t) && sat_idx <= length(buffers.in_atmosphere_sample_t)
        buffers.in_atmosphere_sample_t[sat_idx] = NaN
    end
    return nothing
end

"""
    get_state_anchor_callback(anchors; verbose=true) -> DiscreteCallback

Discrete callback that applies `anchors` (sorted by time) as the solve reaches
each anchor's elapsed time. Every anchor time is registered as a tstop at
initialisation, so the integrator steps onto it exactly; anchors at or before
the initial time are skipped. With `verbose` on, one line per anchor reports
the propagated-minus-anchor position and velocity differences, i.e. the
open-loop drift accumulated since the previous anchor. Supported on the
first-order solver paths; under the gravity-backbone split the callback
throws at initialisation rather than truncating the solve.
"""
function get_state_anchor_callback(anchors::AbstractVector{StateAnchor}; verbose::Bool=true)
    isempty(anchors) && throw(ArgumentError("get_state_anchor_callback needs at least one anchor."))
    sorted = sort(collect(anchors); by=a -> a.elapsed_s)
    times = Float64[a.elapsed_s for a in sorted]
    next = Ref(1)

    function condition(u, t, integrator)
        u = state_view(u, integrator.p)
        k = next[]
        k <= length(times) || return false
        return abs(t - times[k]) <= _STATE_ANCHOR_TIME_TOL_S
    end

    function affect!(integrator)
        u = state_view(integrator)
        p = integrator.p
        t = integrator.t
        # Every anchor at this time is applied in this one invocation: the
        # callback fires once per solver time, so anchors for several
        # satellites at the same instant would otherwise be skipped along
        # with everything after them.
        k = next[]
        @inbounds while k <= length(times) && abs(t - times[k]) <= _STATE_ANCHOR_TIME_TOL_S
            anchor = sorted[k]
            r_before = CallbackServices._state_position_ii(u, anchor.spacecraft_index)
            v_before = CallbackServices._state_velocity_ii(u, anchor.spacecraft_index)
            CallbackServices._set_state_position_velocity_ii!(u, anchor.spacecraft_index, anchor.pos_ii_m, anchor.vel_ii_mps)
            _invalidate_environment_samples!(p, anchor.spacecraft_index)
            count_before = anchor.spacecraft_index <= length(p.orbit_counter) ? p.orbit_counter[anchor.spacecraft_index] : 0
            if anchor.orbit_count !== nothing && anchor.spacecraft_index <= length(p.orbit_counter)
                p.orbit_counter[anchor.spacecraft_index] = anchor.orbit_count
                # The anchored state already holds the burns of earlier orbits.
                for effector in p.args.control_model.control_effectors
                    cancel_superseded_burns!(effector, p, anchor.spacecraft_index, anchor.orbit_count, Float64(t))
                end
            end
            if verbose
                dr = norm(r_before - anchor.pos_ii_m)
                dv = norm(v_before - anchor.vel_ii_mps)
                count_note = anchor.orbit_count === nothing ? "" : " orbit_count=$(anchor.orbit_count) was=$(count_before)"
                println("state_anchor sat=$(anchor.spacecraft_index) index=$k t_s=$t drift_pos_m=$(round(dr, digits=3)) drift_vel_mps=$(round(dv, digits=6))$(count_note)")
            end
            k += 1
        end
        next[] = k
        if applicable(DiffEqBase.derivative_discontinuity!, integrator, true)
            DiffEqBase.derivative_discontinuity!(integrator, true)
        end
        return nothing
    end

    function initialize(cb, u, t, integrator)
        CallbackServices._is_gravity_backbone_state(u) && throw(ArgumentError(
            "Scheduled state anchors are supported on the first-order solver paths only; the gravity-backbone split (SPACEAGORA_SOLVER_MODE=gravity_backbone_split) cannot be re-anchored."
        ))
        first_future = findfirst(tk -> tk > t + _STATE_ANCHOR_TIME_TOL_S, times)
        next[] = first_future === nothing ? length(times) + 1 : first_future
        @inbounds for k in next[]:length(times)
            _maybe_add_control_tstop!(integrator, times[k])
        end
        return nothing
    end

    return DiscreteCallback(condition, affect!; initialize=initialize, save_positions=(false, false))
end

export StateAnchor, get_state_anchor_callback

# Periapsis impulses.
#
# An impulsive velocity change applied at each periapsis of a listed set of
# passes, antiparallel to the velocity relative to the atmosphere. It stands in
# for a published per-pass average (the Venus Express attitude-thruster pulses)
# in a 3-DOF run. Off unless a callback is built from it.

"""
    periapsis_pulse_osculating(pos, vel, mu) -> (period_s, periapsis_radius_m)

Two-body period and periapsis radius of the state; `(Inf, r_p)` or `(NaN, NaN)`
outside the elliptic case is not special-cased beyond returning what the
formulas give.
"""
function periapsis_pulse_osculating(pos::SVector{3, Float64}, vel::SVector{3, Float64}, mu::Float64)
    r = norm(pos)
    h2 = dot(cross(pos, vel), cross(pos, vel))
    a = -mu / (2.0 * (0.5 * dot(vel, vel) - mu / r))
    ecc = sqrt(max(1.0 + 2.0 * (0.5 * dot(vel, vel) - mu / r) * h2 / (mu * mu), 0.0))
    return 2.0 * pi * sqrt(abs(a)^3 / mu), h2 / mu / (1.0 + ecc)
end

const _PULSE_RDOTV_OFFSET = 1.0   # m^2/s; see the condition in get_periapsis_pulse_callback

"""
    get_periapsis_pulse_callback(delta_v_mps, passes; counter_pass_offset=0, spacecraft_index=1, verbose=true)

Continuous callback that, at every periapsis (radial velocity crossing from
negative to positive) of spacecraft `spacecraft_index` whose pass number
`orbit_counter + counter_pass_offset` is in `passes`, subtracts `delta_v_mps`
from the velocity along the unit vector of the velocity relative to the
rotating atmosphere (no wind). With `verbose` on, one `periapsis_pulse` line per
pulse reports the pass, the time, the altitude and the two-body change in period
and periapsis radius the pulse makes. `sat_idx`, the keyword's old name, still
works with a deprecation warning until SpaceAGORA 1.0.
"""
function get_periapsis_pulse_callback(delta_v_mps::Real, passes; counter_pass_offset::Integer=0,
        spacecraft_index=_NOT_PASSED, sat_idx=_NOT_PASSED, verbose::Bool=true)
    index = _renamed_keyword(get_periapsis_pulse_callback, :sat_idx, sat_idx, :spacecraft_index, spacecraft_index, 1)
    index isa Integer || throw(TypeError(:get_periapsis_pulse_callback, "spacecraft_index", Integer, index))
    isfinite(delta_v_mps) && delta_v_mps >= 0 || throw(ArgumentError("periapsis pulse delta_v_mps must be finite and >= 0; got $delta_v_mps."))
    pass_set = Set{Int}(Int.(collect(passes)))
    dv = Float64(delta_v_mps)
    sat = Int(index)
    last_pulsed = Ref(typemin(Int))   # pass already pulsed: the root can be reported more than once at one time

    # The orbit counter's apsis callback also locates the r.v root at periapsis (as an ignored
    # downcrossing). Under DiffEqBase 7, two callbacks sharing one root either re-detect it in turn at
    # the same time indefinitely or the loser of the tie misses it, so the pulse fires at
    # r.v = -_PULSE_RDOTV_OFFSET instead, strictly before periapsis (by r_p / (mu e), about 23 ns at
    # Venus Express). Once a pass is pulsed, the condition holds a positive constant until the pass
    # counter moves on, so the pass cannot be pulsed or its root located again.
    function condition(u, t, integrator)
        u = state_view(u, integrator.p)
        p = integrator.p
        sat <= length(p.orbit_counter) && Int(p.orbit_counter[sat]) + Int(counter_pass_offset) == last_pulsed[] && return 1.0
        return dot(CallbackServices._state_position_ii(u, sat), CallbackServices._state_velocity_ii(u, sat)) + _PULSE_RDOTV_OFFSET
    end

    function affect!(integrator)
        p = integrator.p
        u = state_view(integrator)
        t = Float64(integrator.t)
        pass = sat <= length(p.orbit_counter) ? Int(p.orbit_counter[sat]) + Int(counter_pass_offset) : typemin(Int)
        if !(pass in pass_set) || pass == last_pulsed[]
            # No pulse: the state is untouched, so this event is not a discontinuity.
            if applicable(DiffEqBase.derivative_discontinuity!, integrator, false)
                DiffEqBase.derivative_discontinuity!(integrator, false)
            end
            return nothing
        end
        last_pulsed[] = pass
        pos = CallbackServices._state_position_ii(u, sat)
        vel = CallbackServices._state_velocity_ii(u, sat)
        kin = _stage_environment_kinematics(u.sc[sat], p, t)
        vrel = kin.l_pi' * kin.vel_pp                  # velocity relative to the atmosphere, inertial axes
        new_vel = SVector{3, Float64}(vel - dv * vrel / norm(vrel))
        CallbackServices._set_state_position_velocity_ii!(u, sat, pos, new_vel)
        _invalidate_environment_samples!(p, sat)
        if verbose
            mu = Float64(p.args.environment_model.planet.μ)
            P0, rp0 = periapsis_pulse_osculating(pos, vel, mu)
            P1, rp1 = periapsis_pulse_osculating(pos, new_vel, mu)
            println("periapsis_pulse sat=$sat pass=$pass counter=$(p.orbit_counter[sat]) t_s=$t alt_m=$(kin.alt) dv_mps=$dv dperiod_s=$(P1 - P0) dperiapsis_m=$(rp1 - rp0)")
        end
        if applicable(DiffEqBase.derivative_discontinuity!, integrator, true)
            DiffEqBase.derivative_discontinuity!(integrator, true)
        end
        return nothing
    end

    initialize(cb, u, t, integrator) = (last_pulsed[] = typemin(Int); nothing)

    return ContinuousCallback(condition, affect!, nothing; initialize=initialize)
end

export get_periapsis_pulse_callback
