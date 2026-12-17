# The internal state of a `QuaternionPIDAttitudeControlModel` that a run writes.
const _QuatPIDRunState = NamedTuple{(:h_wheels, :ierr, :held_torque_body, :held_wheel_torque_body, :held_dipole_am2,
    :last_update_s, :initialized, :ticks, :unload_impulse_nms, :held_unload_torque_body, :coasting),
    Tuple{SVector{3, Float64}, SVector{3, Float64}, SVector{3, Float64}, SVector{3, Float64}, SVector{3, Float64},
        Float64, Bool, Int, Float64, SVector{3, Float64}, Bool}}

"""
    _unloading_rod_torque(k_mm, h, h_bias, b_body, m_max_am2) -> (torque_body, dipole_am2)

The rod torque of the momentum-management law `tau_mm = k_mm (h_bias - h)` projected
perpendicular to the field: the dipole `m = (B x tau_mm) / |B|^2` gives `m x B =
tau_mm - (tau_mm . B) B / |B|^2`, the part of `tau_mm` a magnetic torque can produce.
`m` is scaled down to `m_max_am2` when it exceeds it (the torque scales with it). Zero
for a zero or non-finite field.
"""
function _unloading_rod_torque(k_mm::Float64, h::SVector{3, Float64}, h_bias::SVector{3, Float64},
        b_body::SVector{3, Float64}, m_max_am2::Float64)
    zero3 = SVector{3, Float64}(0.0, 0.0, 0.0)
    b2 = dot(b_body, b_body)
    (isfinite(b2) && b2 > 0.0) || return zero3, zero3
    tau_mm = k_mm * (h_bias - h)
    m = cross(b_body, tau_mm) / b2
    nm = norm(m)
    if isfinite(m_max_am2) && nm > m_max_am2
        m = m * (m_max_am2 / nm)
    end
    return cross(m, b_body), m
end

"""
    QuaternionPIDAttitudeControlModel(; inertia, kw, kq, ki, target_times_s, target_q_lb, ...)

Discrete quaternion attitude controller with magnetic momentum management, the
structure of the small-satellite attitude flight software described by Fritz et al.
(2015, eq. 16 and eq. 18-20), as a zero-order-hold control effector (it ticks at the control model's
`control_rates`; the torque is held between ticks). A tick that follows an interval longer than
1.5 control periods adds no wheel momentum or integral increment for the interval, whether or
not the tick is gated. Such a gap is rare on an ungated grid; on a gated grid it is the first
tick (`control_gates`) after the controller was idle. At a gated exit the engine zeroes the held
torques (`release_command!`); the integral state is kept.

With `coast_gains=(kw=..., kq=..., ki=...)` (the form and units of `kw`, `kq`, `ki`; an optional
`k_mm` there replaces the unloading gain on the coast, since `k_mm dt` above 1 makes the unloading
loop overshoot at a slow tick) and the
control model's `control_coast_periods` set to `coast_period_s`, the controller ticks at that slower
period outside the atmosphere (a "slow coast hold") and uses the coast gains there, the main
gains inside. The gain set changes at each atmosphere crossing (`atmosphere_transition!`) and is
part of the checkpoint. Its gap rule then counts a gap from `coast_period_s`, not the control
period, so regular coast ticks integrate; the held torques are not released at an exit.

At each tick, with `q_e` the shortest-rotation error quaternion of the body relative
to the LVLH-relative target (`qv` its vector part, `qs` its scalar part) and
`w_rel = w - w_lvlh` the body rate relative to the rotating LVLH frame, both in
body coordinates,

    ierr  += qv dt
    tau    = kw .* w_rel + kq .* (qv qs) + ki .* ierr + w x (J w + h_w)
    rod    = rod torque of the momentum manager (below)
    h_w   -= (tau - rod) dt                      (wheel momentum, body frame)

The held body torque is `tau - w x h_w`: the wheels' gyroscopic term is in the
command, so the body feels the proportional-derivative-integral part and `w x J w`
only, and the rod torque is cancelled by the wheel torque `tau - rod` (eq. 20). The
gains `kw`, `kq`, `ki` are per axis (negative values give a restoring torque with
the engine's quaternion convention, as the LVLH cascade's do) and `inertia` is the
body inertia the feed-forward uses.

Momentum manager (eq. 18-19), on when `k_mm > 0`: the commanded torque is
`k_mm (h_bias - h_w)`, realized by torque rods as the dipole `m = (B x tau_mm)/|B|^2`
(its component along `B` cannot be produced), limited to `m_max_am2` (default
unlimited). `b_field_body(t, r_ii, q_ib)` returns the measured field in the body
frame in tesla. With `unloading_actuator=:thrusters` (default `:rods`) the same law
is produced by thrusters as a pure body torque, for orbits without a global magnetic
field (Mars): no projection, no field source, each axis clamped to
`thruster_torque_max_nm` (default unlimited). `unload_impulse_nms` accumulates
`norm(held torque) dt`, the effort a propellant estimate needs. The same cross-product law, without bias or the eq. 20 coupling, is
[`MagneticMomentumManagerModel`](@ref).

`target_times_s` and `target_q_lb` give the target LVLH-to-body quaternion (scalar
last) as a step schedule: the quaternion of the last time not after `t` holds (the
first before it begins). `h_wheels_0` and `ierr_0` start the integrators. With
`record_history=true` each tick appends `(t, h_w, tau, tau - rod)` to the `log_*`
vectors, for post-processing (the history is not part of a checkpoint, and it grows by one
entry per tick for the whole run, so leave it off for long runs).

The LVLH angular rate in the rate error is the orbit-normal part `h/r^2` only; out-of-plane
rotation of the LVLH frame is neglected, which is exact for a circular orbit. Unlike
[`MagneticMomentumManagerModel`](@ref), whose `b_field_ii(t, r)` is the inertial field,
`b_field_body(t, r_ii, q_ib)` returns the field in the body frame: flight software
unloads against the magnetometer reading, so the two models are not interchangeable.
"""
mutable struct QuaternionPIDAttitudeControlModel <: AbstractControlEffectorModel
    spacecraft_index::Int
    inertia::SMatrix{3, 3, Float64, 9}
    kw::SVector{3, Float64}
    kq::SVector{3, Float64}
    ki::SVector{3, Float64}
    target_times_s::Vector{Float64}
    target_q_lb::Vector{SVector{4, Float64}}
    h_wheels_0::SVector{3, Float64}
    ierr_0::SVector{3, Float64}
    k_mm::Float64
    h_bias::SVector{3, Float64}
    m_max_am2::Float64
    unloading_actuator::Symbol                # :rods or :thrusters
    thruster_torque_max_nm::Float64           # per-axis limit for :thrusters
    b_field_body::Any                         # (t, r_ii, q_ib) -> B_body [T], or nothing
    record_history::Bool
    # internal discrete state (updated only inside update_control!)
    h_wheels::SVector{3, Float64}
    ierr::SVector{3, Float64}
    held_torque_body::SVector{3, Float64}
    held_wheel_torque_body::SVector{3, Float64}
    held_dipole_am2::SVector{3, Float64}
    last_update_s::Float64
    initialized::Bool
    ticks::Int
    unload_impulse_nms::Float64               # sum of norm(held thruster unloading torque) dt [N m s]
    held_unload_torque_body::SVector{3, Float64}   # thruster unloading torque held since the last tick (zero for rods)
    clock_period_s::Float64                   # the control period the engine reports (`gnc_clock_started!`); NaN before
    coast_gains::Union{Nothing, NTuple{3, SVector{3, Float64}}}   # (kw, kq, ki) outside the atmosphere, or nothing
    coast_period_s::Float64                   # the control model's coast period for this effector (Inf without coast gains)
    coasting::Bool                            # the coast gains are the active ones
    coast_k_mm::Float64                       # k_mm while coasting (k_mm unless coast_gains gives one)
    log_t::Vector{Float64}
    log_h_wheels::Vector{SVector{3, Float64}}
    log_tau::Vector{SVector{3, Float64}}
    log_tau_wheels::Vector{SVector{3, Float64}}
end
function QuaternionPIDAttitudeControlModel(; spacecraft_index=1, inertia, kw, kq, ki,
        target_times_s=[0.0], target_q_lb=[SVector{4, Float64}(0.0, 0.0, 0.0, 1.0)],
        h_wheels_0=SVector{3, Float64}(0.0, 0.0, 0.0), ierr_0=SVector{3, Float64}(0.0, 0.0, 0.0),
        k_mm=0.0, h_bias=SVector{3, Float64}(0.0, 0.0, 0.0), m_max_am2=Inf, b_field_body=nothing,
        unloading_actuator::Symbol=:rods, thruster_torque_max_nm=Inf, record_history=false,
        coast_gains=nothing, coast_period_s=Inf)
    J = SMatrix{3, 3, Float64, 9}(inertia)
    all(isfinite, J) || throw(ArgumentError("inertia must be finite [kg m^2]."))
    gains = map(g -> SVector{3, Float64}(g), (kw, kq, ki))
    all(g -> all(isfinite, g), gains) || throw(ArgumentError("kw, kq and ki must be finite."))
    ts = Float64.(collect(target_times_s))
    qs = [SVector{4, Float64}(q) for q in target_q_lb]
    (!isempty(ts) && length(ts) == length(qs) && issorted(ts)) ||
        throw(ArgumentError("target_times_s must be nonempty, sorted and match target_q_lb in length."))
    all(q -> isfinite(norm(q)) && norm(q) > 0.0, qs) || throw(ArgumentError("target_q_lb needs finite, nonzero quaternions."))
    (isfinite(k_mm) && k_mm >= 0.0) || throw(ArgumentError("k_mm must be finite and >= 0 [1/s], got $k_mm."))
    (m_max_am2 > 0.0 && !isnan(m_max_am2)) || throw(ArgumentError("m_max_am2 must be positive, got $m_max_am2."))
    unloading_actuator in (:rods, :thrusters) ||
        throw(ArgumentError("unloading_actuator must be :rods or :thrusters, got :$unloading_actuator."))
    (thruster_torque_max_nm > 0.0 && !isnan(thruster_torque_max_nm)) ||
        throw(ArgumentError("thruster_torque_max_nm must be positive, got $thruster_torque_max_nm."))
    (k_mm == 0.0 || unloading_actuator === :thrusters || b_field_body !== nothing) ||
        throw(ArgumentError("Rod momentum management (k_mm > 0) needs b_field_body."))
    coast = coast_gains === nothing ? nothing : map(g -> SVector{3, Float64}(g), (coast_gains.kw, coast_gains.kq, coast_gains.ki))
    coast === nothing || (all(g -> all(isfinite, g), coast) && isfinite(coast_period_s) && coast_period_s > 0.0) ||
        throw(ArgumentError("coast_gains must be finite and need a finite coast_period_s > 0 [s]."))
    coast_k_mm = coast_gains !== nothing && hasproperty(coast_gains, :k_mm) ? Float64(coast_gains.k_mm) : Float64(k_mm)
    (isfinite(coast_k_mm) && coast_k_mm >= 0.0 && (coast_k_mm == 0.0) == (k_mm == 0.0)) ||
        throw(ArgumentError("coast_gains.k_mm must be finite, >= 0, and zero only when k_mm is, got $coast_k_mm."))
    h0 = SVector{3, Float64}(h_wheels_0)
    i0 = SVector{3, Float64}(ierr_0)
    z3 = SVector{3, Float64}(0.0, 0.0, 0.0)
    return QuaternionPIDAttitudeControlModel(spacecraft_index, J, gains..., ts, [q / norm(q) for q in qs], h0, i0,
        Float64(k_mm), SVector{3, Float64}(h_bias), Float64(m_max_am2), unloading_actuator,
        Float64(thruster_torque_max_nm), b_field_body, record_history,
        h0, i0, z3, z3, z3, NaN, false, 0, 0.0, z3, NaN, coast, Float64(coast_period_s), false, coast_k_mm, Float64[], SVector{3, Float64}[], SVector{3, Float64}[], SVector{3, Float64}[])
end

_quat_pid_run_state(m::QuaternionPIDAttitudeControlModel) = _QuatPIDRunState((m.h_wheels, m.ierr, m.held_torque_body,
    m.held_wheel_torque_body, m.held_dipole_am2, m.last_update_s, m.initialized, m.ticks, m.unload_impulse_nms,
    m.held_unload_torque_body, m.coasting))

# A run starts from the configured integrator values: nothing the run writes is configuration.
function SimulationLifecycle.initialize_control!(m::QuaternionPIDAttitudeControlModel, u, p, t)
    z3 = SVector{3, Float64}(0.0, 0.0, 0.0)
    m.h_wheels, m.ierr = m.h_wheels_0, m.ierr_0
    m.held_torque_body, m.held_wheel_torque_body, m.held_dipole_am2 = z3, z3, z3
    m.last_update_s, m.initialized, m.ticks, m.unload_impulse_nms = NaN, false, 0, 0.0
    m.held_unload_torque_body = z3
    m.coasting = m.coast_gains !== nothing && hasproperty(p, :shared_buffers) && !p.shared_buffers.in_atmosphere[m.spacecraft_index]
    empty!(m.log_t); empty!(m.log_h_wheels); empty!(m.log_tau); empty!(m.log_tau_wheels)
    return nothing
end

GNCRuntime.gnc_clock_started!(m::QuaternionPIDAttitudeControlModel, period_s, origin_s) = (m.clock_period_s = period_s; nothing)

function SimulationLifecycle.atmosphere_transition!(m::QuaternionPIDAttitudeControlModel, u, p, t, spacecraft_index, inside)
    spacecraft_index == m.spacecraft_index && m.coast_gains !== nothing && (m.coasting = !inside)
    return nothing
end

# The held torques go to zero when the engine releases the command (an inactive
# spacecraft, or an exit from the atmosphere of a gated clock, after which no tick
# may come for hours). The integrators keep their values.
function GNCRuntime.release_command!(m::QuaternionPIDAttitudeControlModel, t, spacecraft_index)
    spacecraft_index == m.spacecraft_index || return nothing
    z3 = SVector{3, Float64}(0.0, 0.0, 0.0)
    m.held_torque_body, m.held_wheel_torque_body, m.held_unload_torque_body, m.held_dipole_am2 = z3, z3, z3, z3
    return nothing
end

SimulationLifecycle.checkpoint_state(m::QuaternionPIDAttitudeControlModel) = _quat_pid_run_state(m)
function SimulationLifecycle.restore_checkpoint_state!(m::QuaternionPIDAttitudeControlModel, data)
    m.h_wheels, m.ierr, m.held_torque_body = data.h_wheels, data.ierr, data.held_torque_body
    m.held_wheel_torque_body, m.held_dipole_am2 = data.held_wheel_torque_body, data.held_dipole_am2
    m.last_update_s, m.initialized, m.ticks = data.last_update_s, data.initialized, data.ticks
    m.unload_impulse_nms, m.held_unload_torque_body = data.unload_impulse_nms, data.held_unload_torque_body
    m.coasting = data.coasting
    return nothing
end

@inline function _target_at(m::QuaternionPIDAttitudeControlModel, t::Float64)::SVector{4, Float64}
    i = searchsortedlast(m.target_times_s, t)
    return m.target_q_lb[max(i, 1)]
end

"""Advance the integrators with the previous held torque, evaluate the law, and hold the new torque."""
function update_control!(m::QuaternionPIDAttitudeControlModel, u, p, t::Float64, sat_idx::Int)
    sat_idx == m.spacecraft_index || return nothing
    pos = SVector{3, Float64}(u.sc[sat_idx].pos)
    vel = SVector{3, Float64}(u.sc[sat_idx].vel)
    q_ib = SVector{4, Float64}(u.sc[sat_idx].q)
    q_ib = q_ib / norm(q_ib)
    w = SVector{3, Float64}(u.sc[sat_idx].ω)
    # Error rotation, body relative to the LVLH-relative target (shared with the LVLH cascade).
    err = lvlh_error_quaternion(pos, vel, q_ib, _target_at(m, t))
    err === nothing && return nothing                               # degenerate orbit: keep the held command
    q_e, R_bi, h_ii, r2 = err

    m.ticks += 1
    dt = m.initialized && isfinite(m.last_update_s) ? t - m.last_update_s : 0.0
    # After a gap the held torque did not act for dt: tick as a first tick. With coast gains the
    # clock ticks every coast period, which is also the longest regular interval at an entry.
    dt > 1.5 * (m.coast_gains === nothing ? m.clock_period_s : m.coast_period_s) && (dt = 0.0)
    if dt > 0.0
        m.h_wheels = m.h_wheels - m.held_wheel_torque_body * dt
        m.unload_impulse_nms += norm(m.held_unload_torque_body) * dt
    end
    qv = SVector{3, Float64}(q_e[1], q_e[2], q_e[3])
    qs = q_e[4]
    w_rel = w - R_bi * (h_ii / r2)
    dt > 0.0 && (m.ierr = m.ierr + qv * dt)
    kw, kq, ki = m.coasting ? m.coast_gains : (m.kw, m.kq, m.ki)
    pid = kw .* w_rel + kq .* (qv * qs) + ki .* m.ierr
    tau = pid + cross(w, m.inertia * w + m.h_wheels)
    rod = zero(SVector{3, Float64})
    dipole = zero(SVector{3, Float64})
    k_mm = m.coasting ? m.coast_k_mm : m.k_mm
    if k_mm > 0.0
        if m.unloading_actuator === :rods
            b_body = SVector{3, Float64}(m.b_field_body(t, pos, q_ib))
            rod, dipole = _unloading_rod_torque(k_mm, m.h_wheels, m.h_bias, b_body, m.m_max_am2)
        else
            rod = clamp.(k_mm * (m.h_bias - m.h_wheels), -m.thruster_torque_max_nm, m.thruster_torque_max_nm)
        end
    end
    m.held_torque_body = pid + cross(w, m.inertia * w)
    m.held_wheel_torque_body = tau - rod
    m.held_dipole_am2 = dipole
    m.held_unload_torque_body = m.unloading_actuator === :thrusters ? rod : zero(SVector{3, Float64})
    m.last_update_s = t
    m.initialized = true
    if m.record_history
        push!(m.log_t, t); push!(m.log_h_wheels, m.h_wheels); push!(m.log_tau, tau); push!(m.log_tau_wheels, tau - rod)
    end
    return nothing
end

"""Return the held body torque; no force."""
function control_wrench(m::QuaternionPIDAttitudeControlModel, x::StateSample, p, t::Float64)
    zero3 = SVector{3, Float64}(0.0, 0.0, 0.0)
    x.spacecraft_index == m.spacecraft_index || return zero3, zero3
    return zero3, m.held_torque_body
end
