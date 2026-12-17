# Private SpaceAGORA projections and atmosphere/frame services for typed EDG.
# The distinct query conventions here are intentional compatibility contracts.
module EDGServices
using ..ConfigTypes: ODEParams
using ..EnvironmentModels: getDensity, _environment_wind
using ..EphemerisTables: _planet_lpi_at_et, _planet_fixed_state_at_et,
    _planet_relative_state
using ..FrameTransforms: rtolatlong, latlongtoNED, rvtoorbitalelement
using LinearAlgebra, StaticArrays

@inline function _edg_control_sat_state(u, spacecraft_index::Int)
    return hasproperty(u, :sc) ? u.sc[spacecraft_index] : u
end

@inline function _edg_control_pos_vel_mass(sc)
    pos = hasproperty(sc, :pos) ? SVector{3, Float64}(sc.pos) : SVector{3, Float64}(sc[1], sc[2], sc[3])
    vel = hasproperty(sc, :vel) ? SVector{3, Float64}(sc.vel) : SVector{3, Float64}(sc[4], sc[5], sc[6])
    mass = hasproperty(sc, :mass) ? Float64(sc.mass) : (length(sc) >= 7 ? Float64(sc[7]) : NaN)
    return pos, vel, mass
end

function _edg_environment_state(p::ODEParams, u, t::Float64, spacecraft_index::Int)
    sc = _edg_control_sat_state(u, spacecraft_index)
    pos, vel, _ = _edg_control_pos_vel_mass(sc)
    args = p.args
    planet = args.environment_model.planet
    pos_pp, vel_pp = _edg_planet_fixed_state(p, pos, vel, t)
    lla = rtolatlong(pos_pp, planet)
    rho, temperature, wind = getDensity(args.environment_model.density_model, lla[1], lla[2], lla[3], t, args.environment_model.wind, p)
    wind = _environment_wind(args.environment_model.wind, wind)
    uD, uN, uE = latlongtoNED(lla)
    wE, wN, wU = wind
    wind_pp = wN * uN + wE * uE - wU * uD
    # `wind` is the air's own velocity relative to the rotating planet in local
    # east/north/up components (GRAM ewWind/nsWind/verticalWind, "Eastward
    # Wind" positive toward east), and `vel_pp` is the spacecraft's velocity
    # relative to the rotating planet, so the airspeed is their difference. The
    # aerodynamic wrench and the T-EDG predictor use the same convention.
    vel_pp_rw = vel_pp - wind_pp
    speed = norm(vel_pp_rw)
    sound_speed = sqrt(max(0.0, planet.γ * planet.R * temperature))
    molecular_speed_ratio = sound_speed > 0.0 ? sqrt(0.5 * planet.γ) * speed / sound_speed : 0.0
    dynamic_pressure = 0.5 * max(0.0, rho) * speed^2
    return (
        altitude_m=Float64(lla[1]),
        rho=max(0.0, rho),
        temperature=max(temperature, eps(Float64)),
        speed=speed,
        molecular_speed_ratio=molecular_speed_ratio,
        dynamic_pressure=dynamic_pressure,
    )
end

@inline function _edg_in_drag_passage(p::ODEParams, env)::Bool
    ei_m = 1e3 * Float64(p.args.environment_model.EI)
    return isfinite(env.altitude_m) && isfinite(ei_m) && env.altitude_m <= ei_m
end

@inline function _edg_ephemeris_time(p::ODEParams, t_abs::Float64)::Float64
    if hasproperty(p, :shared_buffers) && hasproperty(p.shared_buffers, :et_start)
        return p.shared_buffers.et_start[] + t_abs
    end
    return t_abs
end

function _edg_planet_frame_lpi(p::ODEParams, t_abs::Float64)
    planet = p.args.environment_model.planet
    ephemerides_model = p.args.environment_model.ephemerides_model
    return _planet_lpi_at_et(planet, ephemerides_model, p.shared_buffers, _edg_ephemeris_time(p, t_abs))
end

# Planet-fixed state of an inertial one, from the frame table the dynamics read
# (see `_planet_fixed_state_at_et`), so a prediction and the right-hand side agree.
function _edg_planet_fixed_state(p::ODEParams, r::SVector{3, Float64}, v::SVector{3, Float64}, t_abs::Float64)
    environment = p.args.environment_model
    return _planet_fixed_state_at_et(r, v, environment.planet, environment.ephemerides_model,
        p.shared_buffers, _edg_ephemeris_time(p, t_abs))
end

function _edg_targeting_prediction_environment(p::ODEParams, r::SVector{3, Float64}, v::SVector{3, Float64}, t_abs::Float64)
    planet = p.args.environment_model.planet
    l_pi = _edg_planet_frame_lpi(p, t_abs)
    pos_pp, vel_pp = _planet_relative_state(r, v, planet, l_pi)
    lla = rtolatlong(pos_pp, planet)
    rho, temperature, wind = getDensity(
        p.args.environment_model.density_model,
        lla[1],
        lla[2],
        lla[3],
        t_abs,
        p.args.environment_model.wind,
        p,
    )
    wind = _environment_wind(p.args.environment_model.wind, wind)
    uD, uN, uE = latlongtoNED(lla)
    wE, wN, wU = wind
    wind_pp = wN * uN + wE * uE - wU * uD
    # Airspeed: spacecraft velocity minus the air's velocity (see
    # `_edg_environment_state`).
    vel_pp_rw = vel_pp - wind_pp
    speed = norm(vel_pp_rw)
    sound_speed = sqrt(max(0.0, planet.γ * planet.R * temperature))
    speed_ratio = sound_speed > 0.0 ? sqrt(0.5 * planet.γ) * speed / sound_speed : 0.0
    return (
        l_pi=l_pi,
        pos_pp=pos_pp,
        vel_pp=vel_pp,
        vel_pp_rw=vel_pp_rw,
        altitude_m=Float64(lla[1]),
        rho=max(0.0, rho),
        temperature=max(temperature, eps(Float64)),
        speed=speed,
        molecular_speed_ratio=speed_ratio,
        dynamic_pressure=0.5 * max(0.0, rho) * speed^2,
    )
end

function _edg_sample_prediction_atmosphere(p::ODEParams, altitude::Float64, t_abs::Float64)
    rho, temperature, _ = getDensity(
        p.args.environment_model.density_model,
        max(0.0, altitude),
        0.0,
        0.0,
        t_abs,
        p.args.environment_model.wind,
        p,
    )
    return max(0.0, rho), max(temperature, eps(Float64))
end

# The clock of the EDG control ticks, as the engine reports it to the EDG state at
# `gnc_clock_started!` (period and origin, s). A provider call that is passed an
# EDG state carries that state's clock in its prediction context; the engine's
# configuration is not searched.
_edg_state_clock(::Any) = nothing

function _edg_checked_clock(clock)
    clock === nothing && throw(ArgumentError(
        "EDG prediction requires the control clock of the EDG state passed to the provider call."))
    isnan(clock.period) && throw(ArgumentError(
        "EDG prediction requires its configured control effector, whose clock the run reports when it starts."))
    isfinite(clock.period) && clock.period > 0.0 ||
        throw(ArgumentError("EDG prediction requires a positive control period."))
    isfinite(clock.origin) || throw(ArgumentError("EDG prediction requires a finite control-clock origin."))
    return (period=Float64(clock.period), origin=Float64(clock.origin))
end

include(joinpath(@__DIR__, "adapter_queries.jl"))

end # module EDGServices
