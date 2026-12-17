using ComponentArrays

const _APO_TARGET_IDLE = Int64(0)
const _APO_TARGET_COMMAND_ISSUED = Int64(1)
const _APO_TARGET_DISCARDED = Int64(2)

@inline function _ensure_apo_target_state!(guidanceAlg::ApoapsisTargetPeriapsisRaiseGuidanceModel, i::Int64)
    while length(guidanceAlg.command_state) < i
        push!(guidanceAlg.command_state, _APO_TARGET_IDLE)
    end
    return nothing
end

@inline function _wrap_2pi_guidance(θ::Float64)::Float64
    θw = mod(θ, 2pi)
    return θw < 0.0 ? θw + 2pi : θw
end

function _osculating_elements_and_periapsis_direction(pos::SVector{3, Float64}, vel::SVector{3, Float64}, planet)
    rmag = norm(pos)
    vmag2 = dot(vel, vel)
    h = cross(pos, vel)
    hmag = norm(h)
    if !(isfinite(rmag) && rmag > 0.0 && isfinite(vmag2) && isfinite(hmag) && hmag > 0.0)
        return nothing
    end

    specific_energy = 0.5 * vmag2 - planet.μ / rmag
    specific_energy < 0.0 || return nothing
    a = -planet.μ / (2.0 * specific_energy)
    e_vec = cross(vel, h) / planet.μ - pos / rmag
    e = norm(e_vec)
    if !(isfinite(a) && a > 0.0 && isfinite(e) && 0.0 <= e < 1.0)
        return nothing
    end

    true_anomaly = if e > 1e-10
        ν = acos(clamp(dot(e_vec, pos) / (e * rmag), -1.0, 1.0))
        dot(pos, vel) < 0.0 ? 2pi - ν : ν
    else
        0.0
    end
    periapsis_direction = e > 1e-10 ? SVector{3, Float64}(e_vec / e) : SVector{3, Float64}(-pos / rmag)
    return (; a, e, true_anomaly, periapsis_direction)
end

@inline _oblate_altitude_from_radius(radius::Float64, u_pp::SVector{3, Float64}, planet)::Float64 =
    geodetic_altitude(radius, u_pp, planet)

@inline _oblate_surface_radius(u_pp::SVector{3, Float64}, planet)::Float64 =
    ellipsoid_surface_radius(u_pp, planet)

_radius_for_oblate_altitude(target_altitude_m::Float64, u_pp::SVector{3, Float64}, planet)::Float64 =
    radius_for_geodetic_altitude(target_altitude_m, u_pp, planet)

@inline _flight_ratio_scale(r_a_flight_m::Float64, r_a_sim_m::Float64)::Float64 =
    (isfinite(r_a_flight_m) && r_a_flight_m > 0.0 &&
     isfinite(r_a_sim_m) && r_a_sim_m > 0.0) ? clamp(r_a_flight_m / r_a_sim_m, 0.1, 10.0) : 1.0

# The scheduler accepts the latest scaled command on a control tick when
# planning conditions permit it, before apoapsis. Once accepted, the campaign keeps that
# command fixed for its source orbit, including after the burn has completed.
function _flight_apoapsis_ratio_scale(
    guidanceAlg::AerobrakingCampaignPropulsiveManeuverGuidanceModel,
    maneuver_idx::Int,
    u::ComponentVector,
    p::ODEParams,
    i::Int64
)::Float64
    flight = guidanceAlg.maneuver_flight_apoapsis_radius_m
    isempty(flight) && return 1.0
    (maneuver_idx < 1 || maneuver_idx > length(flight)) && return 1.0
    pos = SVector{3, Float64}(u.sc[i].pos)
    vel = SVector{3, Float64}(u.sc[i].vel)
    planet = p.args.environment_model.planet
    elements = _osculating_elements_and_periapsis_direction(pos, vel, planet)
    elements === nothing && return 1.0
    r_a_sim_m = elements.a * (1.0 + elements.e)
    return _flight_ratio_scale(Float64(flight[maneuver_idx]), r_a_sim_m)
end

# Control provides its accepted request through dispatch, without a dependency
# from guidance on ControlHooks. The scheduler already checkpoints this record,
# so campaigns need no new serialized state to remember a completed short burn.
_accepted_campaign_request(::Any, i::Int, orbit::Int) = nothing

# A copy bound to a spacecraft acts on that spacecraft only, also for a direct
# caller; the engine calls it only there.
function update_guidance!(guidanceAlg::AerobrakingCampaignPropulsiveManeuverGuidanceModel, u::ComponentVector, p::ODEParams, t::Float64, i::Int64)
    guidanceAlg.spacecraft_index == 0 || guidanceAlg.spacecraft_index == i || return nothing
    if i < 1 || i > length(p.shared_buffers.maneuver_commands)
        return nothing
    end

    orbit_counter = p.orbit_counter[i]
    for control in p.args.control_model.control_effectors
        accepted = _accepted_campaign_request(control, i, orbit_counter)
        accepted === nothing && continue
        p.shared_buffers.maneuver_commands[i] = PropulsiveManeuverCommand(valid=true,
            delta_v_mps=accepted[1], direction_rad=accepted[2], source_orbit=accepted[3])
        return nothing
    end
    maneuver_idx = findfirst(==(orbit_counter), guidanceAlg.maneuver_orbit_number)

    # Campaign guidance currently emits at most one burn command per orbit by
    # looking up the precomputed passage-to-delta-v table.
    command = if maneuver_idx === nothing
        PropulsiveManeuverCommand(valid=true, source_orbit=orbit_counter)
    else
        delta_v_cmd = Float64(guidanceAlg.maneuver_Δv[maneuver_idx])
        delta_v_cmd *= _flight_apoapsis_ratio_scale(guidanceAlg, maneuver_idx, u, p, i)
        PropulsiveManeuverCommand(
            valid=true,
            delta_v_mps=abs(delta_v_cmd),
            direction_rad=(delta_v_cmd > 0.0 ? 0.0 : π),
            source_orbit=orbit_counter
        )
    end

    p.shared_buffers.maneuver_commands[i] = command
    return nothing
end

function update_guidance!(guidanceAlg::ApoapsisTargetPeriapsisRaiseGuidanceModel, u::ComponentVector, p::ODEParams, t::Float64, i::Int64)
    guidanceAlg.spacecraft_index == 0 || guidanceAlg.spacecraft_index == i || return nothing
    if i < 1 || i > length(p.shared_buffers.maneuver_commands)
        return nothing
    end
    _ensure_apo_target_state!(guidanceAlg, i)

    if guidanceAlg.command_state[i] == _APO_TARGET_DISCARDED
        p.shared_buffers.maneuver_commands[i] = PropulsiveManeuverCommand()
        return nothing
    end

    if guidanceAlg.command_state[i] == _APO_TARGET_COMMAND_ISSUED
        plans = p.shared_buffers.maneuver_burn_plans
        if i <= length(plans) && plans[i].valid
            p.shared_buffers.maneuver_commands[i] = PropulsiveManeuverCommand()
            guidanceAlg.command_state[i] = _APO_TARGET_DISCARDED
        end
        return nothing
    end

    pos = SVector{3, Float64}(u.sc[i].pos)
    vel = SVector{3, Float64}(u.sc[i].vel)
    planet = p.args.environment_model.planet
    elements = _osculating_elements_and_periapsis_direction(pos, vel, planet)
    elements === nothing && return nothing

    a = elements.a
    e = elements.e
    current_apoapsis_radius_m = a * (1.0 + e)
    target_apoapsis_radius_m = Float64(guidanceAlg.target_apoapsis_radius_m)
    if !(isfinite(current_apoapsis_radius_m) && isfinite(target_apoapsis_radius_m))
        return nothing
    end
    current_apoapsis_radius_m <= target_apoapsis_radius_m + guidanceAlg.apoapsis_tolerance_m || return nothing

    ν = _wrap_2pi_guidance(Float64(elements.true_anomaly))
    pre_apoapsis = ν <= π
    distance_to_apoapsis = π - ν
    pre_apoapsis && distance_to_apoapsis <= guidanceAlg.apoapsis_window_rad || return nothing

    ephemerides_model = p.args.environment_model.ephemerides_model
    et = p.shared_buffers.et_start[] + Float64(t)
    l_pi = _planet_lpi_at_et(planet, ephemerides_model, p.shared_buffers, et)
    periapsis_direction_pp = SVector{3, Float64}(l_pi * elements.periapsis_direction)
    periapsis_direction_pp = periapsis_direction_pp / norm(periapsis_direction_pp)
    target_periapsis_radius_m = _radius_for_oblate_altitude(
        Float64(guidanceAlg.target_periapsis_altitude_m),
        periapsis_direction_pp,
        planet
    )
    if !(isfinite(target_periapsis_radius_m) && target_periapsis_radius_m < current_apoapsis_radius_m)
        return nothing
    end

    target_a = 0.5 * (current_apoapsis_radius_m + target_periapsis_radius_m)
    v_current_apoapsis = sqrt(planet.μ * (2.0 / current_apoapsis_radius_m - 1.0 / a))
    v_target_apoapsis = sqrt(planet.μ * (2.0 / current_apoapsis_radius_m - 1.0 / target_a))
    delta_v_mps = v_target_apoapsis - v_current_apoapsis
    if !(isfinite(delta_v_mps) && delta_v_mps > 0.0)
        p.shared_buffers.maneuver_commands[i] = PropulsiveManeuverCommand()
        guidanceAlg.command_state[i] = _APO_TARGET_DISCARDED
        return nothing
    end

    p.shared_buffers.maneuver_commands[i] = PropulsiveManeuverCommand(
        valid=true,
        delta_v_mps=delta_v_mps,
        direction_rad=0.0,
        source_orbit=Int64(p.orbit_counter[i])
    )
    guidanceAlg.command_state[i] = _APO_TARGET_COMMAND_ISSUED
    return nothing
end
