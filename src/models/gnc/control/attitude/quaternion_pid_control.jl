# The internal state of a `QuaternionPIDAttitudeControlModel` that a run writes.
const _QuatPIDRunState = NamedTuple{(:h_wheels, :ierr, :held_torque_body, :held_wheel_torque_body, :held_dipole_am2,
    :last_update_s, :initialized, :ticks),
    Tuple{SVector{3, Float64}, SVector{3, Float64}, SVector{3, Float64}, SVector{3, Float64}, SVector{3, Float64},
        Float64, Bool, Int}}

"""
Rotation-matrix to shortest-rotation quaternion (scalar last, scalar part >= 0), all four
branches, for the error rotation `R_e` of an attitude loop.
"""
function _dcm_error_quaternion(R_e::SMatrix{3, 3, Float64, 9})::SVector{4, Float64}
    tr_e = R_e[1, 1] + R_e[2, 2] + R_e[3, 3]
    q = if tr_e > 0.0
        s = sqrt(tr_e + 1.0) * 2
        SVector{4, Float64}((R_e[2, 3] - R_e[3, 2]) / s, (R_e[3, 1] - R_e[1, 3]) / s, (R_e[1, 2] - R_e[2, 1]) / s, s / 4)
    elseif R_e[1, 1] > R_e[2, 2] && R_e[1, 1] > R_e[3, 3]
        s = sqrt(1.0 + R_e[1, 1] - R_e[2, 2] - R_e[3, 3]) * 2
        SVector{4, Float64}(s / 4, (R_e[1, 2] + R_e[2, 1]) / s, (R_e[1, 3] + R_e[3, 1]) / s, (R_e[2, 3] - R_e[3, 2]) / s)
    elseif R_e[2, 2] > R_e[3, 3]
        s = sqrt(1.0 + R_e[2, 2] - R_e[1, 1] - R_e[3, 3]) * 2
        SVector{4, Float64}((R_e[1, 2] + R_e[2, 1]) / s, s / 4, (R_e[2, 3] + R_e[3, 2]) / s, (R_e[3, 1] - R_e[1, 3]) / s)
    else
        s = sqrt(1.0 + R_e[3, 3] - R_e[1, 1] - R_e[2, 2]) * 2
        SVector{4, Float64}((R_e[1, 3] + R_e[3, 1]) / s, (R_e[2, 3] + R_e[3, 2]) / s, s / 4, (R_e[1, 2] - R_e[2, 1]) / s)
    end
    return q[4] < 0.0 ? -q : q
end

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
`control_rates`; the torque is held between ticks).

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
frame in tesla. The same cross-product law, without bias or the eq. 20 coupling, is
[`MagneticMomentumManagerModel`](@ref).

`target_times_s` and `target_q_lb` give the target LVLH-to-body quaternion (scalar
last) as a step schedule: the quaternion of the last time not after `t` holds (the
first before it begins). `h_wheels_0` and `ierr_0` start the integrators. With
`record_history=true` each tick appends `(t, h_w, tau, tau - rod)` to the `log_*`
vectors, for post-processing (the history is not part of a checkpoint).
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
    log_t::Vector{Float64}
    log_h_wheels::Vector{SVector{3, Float64}}
    log_tau::Vector{SVector{3, Float64}}
    log_tau_wheels::Vector{SVector{3, Float64}}
end
function QuaternionPIDAttitudeControlModel(; spacecraft_index=1, inertia, kw, kq, ki,
        target_times_s=[0.0], target_q_lb=[SVector{4, Float64}(0.0, 0.0, 0.0, 1.0)],
        h_wheels_0=SVector{3, Float64}(0.0, 0.0, 0.0), ierr_0=SVector{3, Float64}(0.0, 0.0, 0.0),
        k_mm=0.0, h_bias=SVector{3, Float64}(0.0, 0.0, 0.0), m_max_am2=Inf, b_field_body=nothing,
        record_history=false)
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
    (k_mm == 0.0 || b_field_body !== nothing) || throw(ArgumentError("Momentum management (k_mm > 0) needs b_field_body."))
    h0 = SVector{3, Float64}(h_wheels_0)
    i0 = SVector{3, Float64}(ierr_0)
    z3 = SVector{3, Float64}(0.0, 0.0, 0.0)
    return QuaternionPIDAttitudeControlModel(spacecraft_index, J, gains..., ts, [q / norm(q) for q in qs], h0, i0,
        Float64(k_mm), SVector{3, Float64}(h_bias), Float64(m_max_am2), b_field_body, record_history,
        h0, i0, z3, z3, z3, NaN, false, 0, Float64[], SVector{3, Float64}[], SVector{3, Float64}[], SVector{3, Float64}[])
end

_quat_pid_run_state(m::QuaternionPIDAttitudeControlModel) = _QuatPIDRunState((m.h_wheels, m.ierr, m.held_torque_body,
    m.held_wheel_torque_body, m.held_dipole_am2, m.last_update_s, m.initialized, m.ticks))

# A run starts from the configured integrator values: nothing the run writes is configuration.
function SimulationLifecycle.initialize_control!(m::QuaternionPIDAttitudeControlModel, u, p, t)
    z3 = SVector{3, Float64}(0.0, 0.0, 0.0)
    m.h_wheels, m.ierr = m.h_wheels_0, m.ierr_0
    m.held_torque_body, m.held_wheel_torque_body, m.held_dipole_am2 = z3, z3, z3
    m.last_update_s, m.initialized, m.ticks = NaN, false, 0
    empty!(m.log_t); empty!(m.log_h_wheels); empty!(m.log_tau); empty!(m.log_tau_wheels)
    return nothing
end

SimulationLifecycle.checkpoint_state(m::QuaternionPIDAttitudeControlModel) = _quat_pid_run_state(m)
function SimulationLifecycle.restore_checkpoint_state!(m::QuaternionPIDAttitudeControlModel, data)
    m.h_wheels, m.ierr, m.held_torque_body = data.h_wheels, data.ierr, data.held_torque_body
    m.held_wheel_torque_body, m.held_dipole_am2 = data.held_wheel_torque_body, data.held_dipole_am2
    m.last_update_s, m.initialized, m.ticks = data.last_update_s, data.initialized, data.ticks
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
    r2 = dot(pos, pos)
    h_ii = cross(pos, vel)
    (r2 > 0.0 && dot(h_ii, h_ii) > 0.0) || return nothing          # degenerate orbit: keep the held command

    m.ticks += 1
    dt = m.initialized && isfinite(m.last_update_s) ? t - m.last_update_s : 0.0
    if dt > 0.0
        m.h_wheels = m.h_wheels - m.held_wheel_torque_body * dt
    end
    # Error rotation, body relative to the LVLH-relative target (the LVLH triad is +Z nadir, +Y = nadir x velocity).
    z_l = -pos / sqrt(r2)
    y_l = normalize(cross(z_l, vel))
    x_l = cross(y_l, z_l)
    R_li = SMatrix{3, 3, Float64, 9}(x_l[1], y_l[1], z_l[1], x_l[2], y_l[2], z_l[2], x_l[3], y_l[3], z_l[3])
    R_bi = rot(q_ib)
    q_e = _dcm_error_quaternion(R_bi * R_li' * rot(_target_at(m, t))')
    qv = SVector{3, Float64}(q_e[1], q_e[2], q_e[3])
    qs = q_e[4]
    w_rel = w - R_bi * (h_ii / r2)
    dt > 0.0 && (m.ierr = m.ierr + qv * dt)
    pid = m.kw .* w_rel + m.kq .* (qv * qs) + m.ki .* m.ierr
    tau = pid + cross(w, m.inertia * w + m.h_wheels)
    rod = zero(SVector{3, Float64})
    dipole = rod
    if m.k_mm > 0.0
        b_body = SVector{3, Float64}(m.b_field_body(t, pos, q_ib))
        rod, dipole = _unloading_rod_torque(m.k_mm, m.h_wheels, m.h_bias, b_body, m.m_max_am2)
    end
    m.held_torque_body = pid + cross(w, m.inertia * w)
    m.held_wheel_torque_body = tau - rod
    m.held_dipole_am2 = dipole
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
