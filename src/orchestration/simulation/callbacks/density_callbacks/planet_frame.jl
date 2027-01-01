# The planet-frame lookup itself lives with the other ephemeris-table lookups in
# PerturbationEffectors, so the harmonics force reads the same table. It is
# compiled once there and never inlined, for the reason given at its definition;
# `_planet_lpi_at` is kept `@noinline` as well, since the serial route and the
# flat route's pre-fill reach it from different sites.
using ..DynamicEffectors.PerturbationEffectors: _planet_lpi_from_cache, _planet_lpi_at_et, _planet_relative_state,
    _planet_fixed_state_at_et, _sun_direction_at_et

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

# The package's root module: what a component's type must belong to for the
# audit in `_rhs_cannot_read_planet_lpi`.
const _PACKAGE_ROOT = Base.moduleroot(@__MODULE__)

# Whether `T`, and every type it is parameterized by, is one of this package's
# own or plain data (Core, Base, StaticArrays). A type from another module holds
# code this package has not audited, e.g. a user's effector or a closure.
function _is_built_in_type(T::Type)::Bool
    T isa Union && return all(_is_built_in_type, Base.uniontypes(T))
    T isa DataType || return false
    own = T <: StaticArray || parentmodule(T) in (Core, Base) || Base.moduleroot(parentmodule(T)) === _PACKAGE_ROOT
    return own && all(P -> !(P isa Type) || _is_built_in_type(P), T.parameters)
end

@inline _is_built_in(x) = _is_built_in_type(typeof(x))

_interlinks_are_built_in(::Nothing) = true
function _interlinks_are_built_in(model)::Bool
    return _is_built_in(model) && all(_is_built_in, model.graph.edge_properties) &&
           all(_is_built_in, model.ground_stations) &&
           all(ends -> _is_built_in(ends[1]) && _is_built_in(ends[2]), model.edge_terminals)
end

# Hardware a spacecraft carries whose type a user can extend and whose hooks the
# right-hand side calls: custom actuators, data sources and the schedule
# function of a compliant attachment.
_spacecraft_is_built_in(sc)::Bool =
    all(link -> all(_is_built_in, link.custom_actuators) && all(_is_built_in, link.data_sources), sc.links) &&
    all(attachment -> _is_built_in(attachment.rest_schedule), sc.attachments)

"""
    _rhs_cannot_read_planet_lpi(p) -> Bool

Whether no component the run's right-hand side calls can read `planet.L_PI`,
which the planet-frame callback rewrites at the end of every accepted step. It
is true when each of them is one of the package's own types: the dynamic and
control effectors (which include the facet, propulsion and wheel models), the
interlink model with its links, terminals and ground stations, the density,
thermal and ephemerides models, the planet, the contact models, and a
spacecraft's custom actuators and data sources. None of those reads it: the
effectors and the station ends take the planet's frame at the time of the
evaluation (`_planet_lpi_at`, `_station_planet_frame`), and the scheduler, the
one reader of the current matrix, runs in a callback. A type from any other
module (a user's, an extension package's) is not audited and answers false.

If a built-in component starts reading `planet.L_PI` (directly or through the
three-argument `r_intor_p!` and `r_pintor_i`) in a right-hand-side hook, this
function must stop answering true for it.
"""
function _rhs_cannot_read_planet_lpi(p)::Bool
    args = p.args
    env = args.environment_model
    return all(_is_built_in, args.dynamics_model.dynamic_effectors) &&
           all(_is_built_in, args.control_model.control_effectors) &&
           all(_is_built_in, (env.planet, env.density_model, env.thermal_model, env.ephemerides_model)) &&
           all(_is_built_in, args.contact_models) &&
           _interlinks_are_built_in(args.interlink_model) &&
           all(_spacecraft_is_built_in, args.dynamics_model.spacecraft)
end

# With `reuse_derivative`, the callback leaves the derivative the solver computed
# at the end of the step for the next step to start from, unless a component
# could read the frame this callback rewrites (`_rhs_cannot_read_planet_lpi`).
# Only the caller that solves with Tsit5 may ask: its step start is the only
# thing the flag changes there (a stiff method rebuilds its Jacobian and a
# multistep method restarts on it). Callbacks that do change what the right-hand
# side reads declare it themselves, and any callback that says nothing counts as
# a change, so the derivative is still evaluated again after those.
function update_planet_frame_callback(; reuse_derivative::Bool=false)
    reuse = Ref(false)

    function refresh!(p, t)
        p.args.environment_model.planet.L_PI .= _planet_lpi_at(p, t)
        # Invalidate _rhs_execution_plan's per-step cache (setup.jl / runtime_types.jl's
        # rhs_plan_step_cache) here since this callback already runs exactly once per
        # accepted step, unconditionally, for every non-backbone-mode solve -- the same
        # boundary the cache needs, with no extra CallbackSet entry required. With
        # SPACEAGORA_RHS_PLAN_STEP_CACHE off (default) the cache is never filled, so
        # clearing it unconditionally is a no-op and spares a per-step ENV parse.
        # The plan chooses threads and batching, never the arithmetic of a force, so
        # the derivative the solver kept is the one the next plan would compute.
        p.shared_buffers.rhs_plan_step_cache[] = nothing
    end

    condition(u, t, integrator) = true
    function affect!(integrator)
        refresh!(integrator.p, integrator.t)
        # A step that lands on a stop time has its end moved there by rounding, after
        # the last stage was evaluated at `tprev + dt`. Where the two differ, the
        # derivative is evaluated again at the time the next step starts from.
        if reuse[] && integrator.t == integrator.tprev + integrator.dt
            DiffEqBase.derivative_discontinuity!(integrator, false)
        end
        return nothing
    end

    function init_affect!(cb, u, t, integrator)
        p = integrator.p
        p.shared_buffers.et_start[] = ephemerides_epoch_seconds(p.args.environment_model.ephemerides_model, p.args.initial_time)
        reuse[] = reuse_derivative && _rhs_cannot_read_planet_lpi(p)
        # Initialization leaves the solver's flag as the other initializers set it.
        refresh!(p, integrator.t) # Call at the start of the simulation to initialize the planet frame
    end

    # Housekeeping, not an event: the affect writes p and never u, so the
    # integrator's before/after saves (the DiscreteCallback default) would only
    # append two more copies of every accepted step to the solution.
    return DiscreteCallback(condition, affect!; initialize=init_affect!, save_positions=(false, false))
end
