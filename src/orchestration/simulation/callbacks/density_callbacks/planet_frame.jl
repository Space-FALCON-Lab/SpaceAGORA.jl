# The planet-frame lookup itself lives with the other ephemeris-table lookups in
# PerturbationEffectors, so the harmonics force reads the same table. It is
# compiled once there and never inlined, for the reason given at its definition;
# `_planet_lpi_at` is kept `@noinline` as well, since the serial route and the
# flat route's pre-fill reach it from different sites.
using ..DynamicEffectors.PerturbationEffectors: _planet_lpi_from_cache, _planet_lpi_at_et

@noinline function _planet_lpi_at(p, t::Float64)::SMatrix{3, 3, Float64}
    return _planet_lpi_at_et(
        p.args.environment_model.planet,
        p.args.environment_model.ephemerides_model,
        p.shared_buffers,
        p.shared_buffers.et_start[] + t,
    )
end

# The planet-fixed rotation that ground-station link ends read at `t` in a
# right-hand-side evaluation or a saved row: the planet's frame at `t`, so a
# station moves through a step rather than holding its place at the step's
# start. `nothing` in a run without stations, and at a time that is not finite,
# where a station end reads the planet's current `L_PI`.
@inline _station_planet_frame(p, t) =
    has_ground_stations(p.args.interlink_model) && isfinite(t) ? _planet_lpi_at(p, Float64(t)) : nothing

@noinline function _planet_relative_state(
    pos_ii::SVector{3, Float64},
    vel_ii::SVector{3, Float64},
    planet,
    l_pi::SMatrix{3, 3, Float64}
)::Tuple{SVector{3, Float64}, SVector{3, Float64}}
    pos_pp = SVector{3, Float64}(l_pi * pos_ii)
    # planet.ω is the spin vector in the planet-fixed frame (pole = +z there), so
    # the transport term must be evaluated AFTER rotating into that frame; taking
    # the cross product in J2000 axes points the co-rotation velocity along the
    # J2000 pole instead of the body pole (~250 m/s misdirected at Mars periapsis).
    vel_pp = SVector{3, Float64}(l_pi * vel_ii - cross(planet.ω, pos_pp))
    return pos_pp, vel_pp
end

function update_planet_frame_callback()
    condition(u, t, integrator) = true
    function affect!(integrator)
        p = integrator.p
        p.args.environment_model.planet.L_PI .= _planet_lpi_at(p, integrator.t)
        # Invalidate _rhs_execution_plan's per-step cache (setup.jl / runtime_types.jl's
        # rhs_plan_step_cache) here since this callback already runs exactly once per
        # accepted step, unconditionally, for every non-backbone-mode solve -- the same
        # boundary the cache needs, with no extra CallbackSet entry required. With
        # SPACEAGORA_RHS_PLAN_STEP_CACHE off (default) the cache is never filled, so
        # clearing it unconditionally is a no-op and spares a per-step ENV parse.
        p.shared_buffers.rhs_plan_step_cache[] = nothing
    end

    function init_affect!(cb, u, t, integrator)
        p = integrator.p
        p.shared_buffers.et_start[] = ephemerides_epoch_seconds(p.args.environment_model.ephemerides_model, p.args.initial_time)
        affect!(integrator) # Call the affect! function at the start of the simulation to initialize the planet frame
    end

    # Housekeeping, not an event: the affect writes p and never u, so the
    # integrator's before/after saves (the DiscreteCallback default) would only
    # append two more copies of every accepted step to the solution.
    return DiscreteCallback(condition, affect!; initialize=init_affect!, save_positions=(false, false))
end
