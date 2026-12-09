"""
    LVLHCascadeAttitudeControlModel <: AbstractForceTorqueModel

Closed-loop LVLH-pointing attitude controller as a dynamic effector: an outer
proportional attitude loop commands a rate-limited body rate toward a fixed
LVLH-relative attitude setpoint, and an inner proportional rate loop converts
the rate error into a body torque with a per-axis saturation. This cascade
(rate-command) architecture is the common small-satellite ADCS structure
(e.g. Blue Canyon XACT-class flight software).

    omega_cmd = clamp.(-k_out .* theta_err, -w_max, w_max)
    tau       = clamp.(k_rate .* (omega_cmd - omega_rel), -tau_max, tau_max)

`theta_err` is the small-angle rotation vector (body coordinates) from the
commanded attitude to the current attitude, extracted from
`R_err = R_bl * R_cmd'`; `omega_rel` is the body rate relative to the rotating
LVLH frame. The LVLH triad is +Z nadir, +Y = nadir x velocity (negative orbit
normal), +X completing (near along-track), and `q_cmd_lb` is the commanded
LVLH-to-body quaternion (scalar-last, identity = LVLH-aligned).

The torque is applied directly to the body (zero force): the actuator stack
(wheel allocation, momentum management) is abstracted into `tau_max`. The
control law is evaluated continuously at the integrator rate — a
flight-software discrete update (a few Hz) is well inside the closed-loop
bandwidth this law can express, so the continuous approximation is benign for
tracking studies. Signs follow the engine's own conventions
([`quaternion_derivative`](@ref) gives `theta_dot = +omega_body` near
identity), which the probe suite pins with an end-to-end convergence test.
Returns zero wrench when attitude state is unavailable.
"""
struct LVLHCascadeAttitudeControlModel <: AbstractForceTorqueModel
    q_cmd_lb::SVector{4, Float64}
    k_out::SVector{3, Float64}
    w_max::Float64
    k_rate::SVector{3, Float64}
    tau_max::Float64
    tau_ff::SVector{3, Float64}

    function LVLHCascadeAttitudeControlModel(;
        q_cmd_lb::AbstractVector{<:Real}=SVector{4, Float64}(0.0, 0.0, 0.0, 1.0),
        k_out::AbstractVector{<:Real},
        w_max::Real,
        k_rate::AbstractVector{<:Real},
        tau_max::Real,
        tau_ff::AbstractVector{<:Real}=SVector{3, Float64}(0.0, 0.0, 0.0),
    )
        q = SVector{4, Float64}(q_cmd_lb...)
        qn = norm(q)
        (isfinite(qn) && qn > 0) ||
            throw(ArgumentError("q_cmd_lb must be a finite, nonzero quaternion"))
        ko = SVector{3, Float64}(k_out...)
        kr = SVector{3, Float64}(k_rate...)
        all(isfinite, ko) && all(>=(0.0), ko) ||
            throw(ArgumentError("k_out must be finite and nonnegative [1/s]"))
        all(isfinite, kr) && all(>=(0.0), kr) ||
            throw(ArgumentError("k_rate must be finite and nonnegative [N m s]"))
        (isfinite(w_max) && w_max > 0) ||
            throw(ArgumentError("w_max must be finite and positive [rad/s]"))
        (isfinite(tau_max) && tau_max > 0) ||
            throw(ArgumentError("tau_max must be finite and positive [N m]"))
        tf = SVector{3, Float64}(tau_ff...)
        all(isfinite, tf) ||
            throw(ArgumentError("tau_ff must be finite [N m]"))
        return new(q / qn, ko, Float64(w_max), kr, Float64(tau_max), tf)
    end
end

"""
    _lvlh_cascade_torque(model, pos_ii, vel_ii, q_ib, w_body)

Body-frame control torque of [`LVLHCascadeAttitudeControlModel`](@ref) for the
given inertial position/velocity and attitude state. Returns zero for
degenerate orbits (near-zero radius or angular momentum).
"""
@inline function _lvlh_cascade_torque(
    model::LVLHCascadeAttitudeControlModel,
    pos_ii::SVector{3, Float64},
    vel_ii::SVector{3, Float64},
    q_ib::SVector{4, Float64},
    w_body::SVector{3, Float64},
)::SVector{3, Float64}
    err = lvlh_error_quaternion(pos_ii, vel_ii, q_ib, model.q_cmd_lb)
    err === nothing && return SVector{3, Float64}(0.0, 0.0, 0.0)
    q_e, R_bi, h_ii, r2 = err
    qv = SVector{3, Float64}(q_e[1], q_e[2], q_e[3])
    sv = norm(qv)
    theta_err = sv > 1e-12 ? (2.0 * atan(sv, q_e[4]) / sv) * qv : 2.0 * qv
    # Body-frame LVLH feed-forward: with the body-rate quaternion kinematics
    # (see quaternion_derivative), the state that tracks the LVLH frame is
    # its rotation rate expressed in BODY coordinates — pinned by the
    # torque-free tracking and closed-loop convergence probes.
    w_lvlh_body = R_bi * (h_ii / r2)
    w_rel = w_body - w_lvlh_body
    w_cmd = clamp.(-model.k_out .* theta_err, -model.w_max, model.w_max)
    # tau_ff: constant body-frame feedforward torque, the stateless equivalent
    # of converged integral action against a quasi-steady disturbance (a pure
    # PD cascade holds a steady offset error of |tau_dist| / (k_rate*k_out)
    # under a constant torque; the feedforward nulls it). True discrete-rate
    # integral action belongs in a stateful control effector - a continuous
    # wrench cannot hold accumulator state correctly under adaptive stepping.
    return clamp.(model.k_rate .* (w_cmd - w_rel) + model.tau_ff, -model.tau_max, model.tau_max)
end

@inline environment_requirements(::LVLHCascadeAttitudeControlModel) = EffectorEnvironmentRequirements()

@inline function wrench(
    model::LVLHCascadeAttitudeControlModel,
    x::StateSample,
    env::EnvironmentSample,
    t::Float64,
)::Tuple{SVector{3, Float64}, SVector{3, Float64}}
    zero_wrench = (SVector{3, Float64}(0.0, 0.0, 0.0), SVector{3, Float64}(0.0, 0.0, 0.0))
    if x.q_ib === nothing || x.ω_body === nothing
        return zero_wrench
    end
    torque = _lvlh_cascade_torque(model, x.pos_ii, x.vel_ii, x.q_ib, x.ω_body)
    return SVector{3, Float64}(0.0, 0.0, 0.0), torque
end
