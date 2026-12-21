const IMPACT_ALTITUDE_M = 50_000.0

# DiffEqBase 7.21+ delivers all simultaneous events in one signed mask:
# +1 is an upcrossing, -1 is a downcrossing, and 0 did not trigger. Keep the
# per-spacecraft effects and their direction filters in one shared adapter.
function _directional_vector_callback(condition!, up!, down!, num_sats::Int; kwargs...)
    function affect_events!(integrator, events)
        handled = false
        for idx in eachindex(events)
            direction = events[idx]
            if direction > 0 && up! !== nothing
                up!(integrator, idx)
                handled = true
            elseif direction < 0 && down! !== nothing
                down!(integrator, idx)
                handled = true
            end
        end
        # The new vector API locates either direction. An ignored crossing
        # does not change state or require rebuilding derivatives/caches.
        if !handled && applicable(DiffEqBase.derivative_discontinuity!, integrator, false)
            DiffEqBase.derivative_discontinuity!(integrator, false)
        end
        return nothing
    end
    return VectorContinuousCallback(condition!, affect_events!, num_sats; kwargs...)
end

# Osculating two-body periapsis radius, or Inf when the state is not bound.
function _periapsis_radius(r::AbstractVector, v::AbstractVector, μ::Real)
    norm(v)^2 / 2 - μ / norm(r) >= 0 && return Inf
    h = cross(r, v)
    e = norm(cross(v, h) / μ - r / norm(r))
    return dot(h, h) / μ / (1 + e)
end

# One impact event per spacecraft. With `stop_on_entry`, a second block of
# events stops a spacecraft that is below the entry interface on a bound
# trajectory whose periapsis is below the impact altitude: it has lost its orbit
# inside the atmosphere, where the drag is so stiff that the adaptive solver
# would crawl at dt ~ 1e-5 s toward the impact altitude until memory runs out.
# Testing the periapsis rather than the speed leaves alone a near-circular orbit
# that lies entirely below the interface, and an aerobraking periapsis, which is
# above the impact altitude. The entry stop is off by default because an entry
# or deorbit run is meant to fly through the interface. Inactive and excluded
# spacecraft are pinned positive so they cannot trigger a later root-find.
function get_impact_callback(num_sats::Int; excluded_spacecraft=nothing, stop_on_entry::Bool=false)
    excluded(i) = excluded_spacecraft !== nothing && excluded_spacecraft[i]

    function condition!(out, u, t, integrator)
        u = state_view(u, integrator.p)
        p = integrator.p
        planet = p.args.environment_model.planet
        h_EI = 1e3 * p.args.environment_model.EI
        @inbounds for i in 1:num_sats
            if excluded(i) || (stop_on_entry && !p.is_active[i])
                out[i] = 1.0
                stop_on_entry && (out[num_sats + i] = 1.0)
                continue
            end
            r_vec = CallbackServices._state_position_ii(u, i)
            r = norm(r_vec)
            out[i] = r - planet.Rp_e - IMPACT_ALTITUDE_M
            stop_on_entry || continue
            r_p = _periapsis_radius(r_vec, CallbackServices._state_velocity_ii(u, i), planet.μ)
            # Unbound states are not suborbital. Otherwise one continuous
            # function whose downcrossing means "below EI with the periapsis
            # below the impact altitude".
            out[num_sats + i] = isinf(r_p) ? 1.0 :
                max(r_p - planet.Rp_e - IMPACT_ALTITUDE_M, r - planet.Rp_e - h_EI)
        end
    end

    function deactivate!(integrator, idx::Int, cause::String, message::String)
        p = integrator.p
        if p.is_active[idx] && !excluded(idx)
            if callback_verbose(integrator)
                println(message)
            end
            p.is_active[idx] = false
            _apply_active_phase_solver_settings!(integrator)
            if CallbackServices._is_gravity_backbone_state(integrator.u)
                integrator.u.x[1].sc[idx].vel .= 0.0
            end
            if all(p.is_active .== false)
                if callback_verbose(integrator)
                    println("All satellites have $(cause == "impact" ? "impacted" : "stopped ($cause))"). Stopping simulation.")
                end
                # Terminated retcode is shared with the orbit-count stop; the cause
                # matters when reading long-mission studies, so always say which.
                println("termination_cause=$cause sat=$idx t_s=$(integrator.t)")
                terminate!(integrator)
            end
        end
    end

    function affect_downcrossing!(integrator, event::Int64)
        if event <= num_sats
            deactivate!(integrator, event, "impact",
                        "Impact detected for satellite $event at time $(integrator.t) seconds at altitude <= $(IMPACT_ALTITUDE_M * 1e-3) km!")
        else
            idx = event - num_sats
            deactivate!(integrator, idx, "entry",
                        "Suborbital entry detected below the entry interface for satellite $idx at time $(integrator.t) seconds!")
        end
    end

    return _directional_vector_callback(condition!, nothing, affect_downcrossing!,
                                        stop_on_entry ? 2 * num_sats : num_sats)
end

# Terrain coordinates are planetocentric; geodetic latitude would sample a
# different part of a DEM on an oblate planet. This is an opt-in event only.
function _touchdown_specs(args, num_sats::Int)
    specs = Any[nothing for _ in 1:num_sats]
    for effector in args.control_model.control_effectors, i in 1:num_sats
        spec = touchdown_spec(effector, i)
        spec === nothing && continue
        specs[i] === nothing || throw(ArgumentError("multiple touchdown specifications for spacecraft index $i"))
        spec isa NamedTuple && all(k -> hasproperty(spec, k),
            (:terrain, :reference_radius_m, :height_m, :on_touchdown)) ||
            throw(ArgumentError("touchdown_spec must return nothing or a complete touchdown NamedTuple"))
        spec.terrain isa AbstractTerrainModel || throw(ArgumentError("touchdown terrain must be an AbstractTerrainModel"))
        radius, height = spec.reference_radius_m, spec.height_m
        radius isa Real && isfinite(radius) && radius > 0 ||
            throw(ArgumentError("touchdown reference_radius_m must be finite and positive"))
        height isa Real && isfinite(height) && height >= 0 ||
            throw(ArgumentError("touchdown height_m must be finite and nonnegative"))
        radius, height = try
            Float64(radius), Float64(height)
        catch
            throw(ArgumentError("touchdown dimensions must be representable as Float64"))
        end
        isfinite(radius) && radius > 0 && isfinite(height) ||
            throw(ArgumentError("touchdown dimensions must be finite, with positive radius, after Float64 conversion"))
        spec.terrain isa DEMTerrainModel && spec.terrain.reference_radius_m != radius &&
            throw(ArgumentError("touchdown reference radius must match the DEM terrain model"))
        zero3 = SVector{3, Float64}(0.0, 0.0, 0.0)
        applicable(spec.on_touchdown, 0.0, zero3, zero3, i) ||
            throw(ArgumentError("touchdown on_touchdown must accept (t, r_p, v_p, spacecraft_index)"))
        specs[i] = (terrain=spec.terrain, reference_radius_m=radius,
                    height_m=height, on_touchdown=spec.on_touchdown)
    end
    return specs
end

@inline function _touchdown_fixed_state(u, t, p, i::Int)
    r_i, v_i = CallbackServices._state_position_ii(u, i), CallbackServices._state_velocity_ii(u, i)
    env = p.args.environment_model
    et = p.shared_buffers.et_start[] + Float64(t)
    return _planet_fixed_state_at_et(r_i, v_i, env.planet, env.ephemerides_model, p.shared_buffers, et)
end

function get_touchdown_callback(specs)
    num_sats = length(specs)
    function condition!(out, u, t, integrator)
        u = state_view(u, integrator.p)
        p = integrator.p
        @inbounds for i in 1:num_sats
            spec = specs[i]
            if spec === nothing || !p.is_active[i]
                out[i] = 1.0
                continue
            end
            r_p, _ = _touchdown_fixed_state(u, t, p, i)
            radius = norm(r_p)
            isfinite(radius) && radius > 0 || throw(ArgumentError("touchdown position must have a finite positive radius"))
            _, lat, lon = rtolatlongrad(r_p, p.args.environment_model.planet)
            ground_radius = terrain_radius(spec.terrain, rad2deg(lat), rad2deg(lon), spec.reference_radius_m)
            out[i] = radius - ground_radius - spec.height_m
        end
        return nothing
    end
    function affect_downcrossing!(integrator, idx::Int64)
        p, spec = integrator.p, specs[idx]
        (spec === nothing || !p.is_active[idx]) && return nothing
        r_p, v_p = _touchdown_fixed_state(state_view(integrator), integrator.t, p, idx)
        spec.on_touchdown(Float64(integrator.t), r_p, v_p, idx)
        p.is_active[idx] = false
        _apply_active_phase_solver_settings!(integrator)
        if CallbackServices._is_gravity_backbone_state(integrator.u)
            integrator.u.x[1].sc[idx].vel .= 0.0
        end
        if all(!, p.is_active)
            println("termination_cause=touchdown sat=$idx t_s=$(integrator.t)")
            terminate!(integrator)
        end
        return nothing
    end
    function initialize!(callback, u, t, integrator)
        values = zeros(num_sats)
        u = state_view(u, integrator.p)
        condition!(values, u, t, integrator)
        for i in 1:num_sats
            # A landed craft resumed active sits on the event root (last-digit sign arbitrary): reject only starts below it by more than the position's resolution.
            if specs[i] !== nothing && integrator.p.is_active[i] &&
               values[i] < -eps(norm(first(_touchdown_fixed_state(u, t, integrator.p, i))))
                throw(ArgumentError("spacecraft index $i must start above terrain plus touchdown clearance"))
            end
        end
        return nothing
    end
    return _directional_vector_callback(condition!, nothing, affect_downcrossing!, num_sats;
                                    initialize=initialize!)
end

function get_orbit_end_callback(num_sats::Int)
    function condition!(out, u, t, integrator)
        u = state_view(u, integrator.p)
        # Use radial-velocity root events for orbit bookkeeping.
        # At apoapsis, dot(r,v) crosses + -> -, so -dot(r,v) crosses - -> + (upcrossing),
        # which matches the single affect! handler below.
        @inbounds for i in 1:num_sats
            pos = CallbackServices._state_position_ii(u, i)
            vel = CallbackServices._state_velocity_ii(u, i)
            out[i] = -dot(pos, vel)
        end
    end

    # A burn discontinuity at apoapsis can make the root finder report one crossing
    # twice (Venus Express PLM2: counter 41 -> 43). A real apoapsis is half a period
    # after the last counted one at the earliest, so a closer upcrossing is ignored.
    last_apo_t = fill(-Inf, num_sats)
    function affect!(integrator, idx::Int64)
        p = integrator.p
        t = Float64(integrator.t)
        pos = CallbackServices._state_position_ii(state_view(integrator), idx)
        vel = CallbackServices._state_velocity_ii(state_view(integrator), idx)
        mu = p.args.environment_model.planet.μ
        energy = 0.5 * dot(vel, vel) - mu / norm(pos)
        if energy < 0 && abs(t - last_apo_t[idx]) < π * mu / (-2 * energy)^1.5  # half the osculating period
            return nothing
        end
        last_apo_t[idx] = t

        p.orbit_counter[idx] += 1 # Increment the orbit counter in the shared buffers
        completed_orbits = p.orbit_counter[idx] - 1
        target_orbits = p.args.mission_configuration.number_of_orbits
        if callback_verbose(integrator)
            println("Orbit $(completed_orbits) completed by Satellite $idx at time $(integrator.t) seconds!")
        end

        # MissionOrbits should end when every active satellite reaches the requested
        # number of completed orbits, analogous to drag-passage event termination.
        if p.args.mission_configuration.mission_type == MissionOrbits && completed_orbits >= target_orbits
            all_active_reached_target = true
            @inbounds for sat_idx in eachindex(p.orbit_counter)
                if p.is_active[sat_idx] && (p.orbit_counter[sat_idx] - 1) < target_orbits
                    all_active_reached_target = false
                    break
                end
            end
            if all_active_reached_target
                if callback_verbose(integrator)
                    println("Target orbit count reached for all active satellites. Stopping simulation.")
                end
                println("termination_cause=orbit_count sat=$idx orbits=$completed_orbits t_s=$(integrator.t)")
                if applicable(terminate!, integrator)
                    terminate!(integrator)
                end
            end
        end
    end

    return _directional_vector_callback(condition!, affect!, nothing, num_sats)
end

function get_entry_end_callback(num_sats::Int, args::SimulationConfiguration)
    target_entries = _entry_target_count()
    target_entries > 0 || throw(ArgumentError("Entry target callback requires SPACEAGORA_ENTRY_TARGET_COUNT > 0"))
    entry_interface_m = args.environment_model.EI * 1e3

    function condition!(out, u, t, integrator)
        u = state_view(u, integrator.p)
        p = integrator.p
        planet = p.args.environment_model.planet
        @inbounds for i in 1:num_sats
            if !p.is_active[i]
                out[i] = 1.0
                continue
            end
            alt = norm(CallbackServices._state_position_ii(u, i)) - planet.Rp_e
            out[i] = alt - entry_interface_m
        end
    end

    affect_downcrossing!(integrator, idx::Int64) = _record_atmosphere_entry!(integrator, idx, target_entries)
    return _directional_vector_callback(condition!, nothing, affect_downcrossing!, num_sats)
end

# Shared by the standalone entry limit and the combined atmosphere crossing.
# The counter changes only for an active spacecraft's downward crossing.
function _record_atmosphere_entry!(integrator, idx::Int, target_entries::Int)
    p = integrator.p
    p.is_active[idx] || return nothing
    counts = p.shared_buffers.entry_counter
    counts[idx] += 1
    if callback_verbose(integrator)
        println("Entry $(counts[idx]) detected for Satellite $idx at time $(integrator.t) seconds!")
    end
    if counts[idx] >= target_entries &&
            all(i -> !p.is_active[i] || counts[i] >= target_entries, eachindex(counts))
        if callback_verbose(integrator)
            println("Target entry count reached for all active satellites. Stopping simulation.")
        end
        applicable(terminate!, integrator) && terminate!(integrator)
    end
    return nothing
end

# Reconcile the whole simultaneous-event mask once. Delivered directions are
# authoritative even when large elapsed times put a root outside the geometric
# roundoff band. Undelivered members retain the geometric/radial convention.
function _refresh_crossing_atmosphere_flags!(integrator, events)
    p = integrator.p
    boundary = p.args.environment_model.planet.Rp_e + p.args.environment_model.EI * 1e3
    previous_inside = copy(p.shared_buffers.in_atmosphere)
    for i in eachindex(p.is_active)
        now_inside = CallbackServices._inside_atmosphere_at_state(state_view(integrator), i, boundary)
        events[i] != 0 && (now_inside = events[i] < 0)
        # An exit invalidates a vacuum prediction even if this member's own
        # callback was omitted from a simultaneous event by the solver library.
        if !now_inside && (events[i] > 0 || p.shared_buffers.in_atmosphere[i]) &&
           i <= length(p.shared_buffers.vacuum_gram_caches)
            cache = p.shared_buffers.vacuum_gram_caches[i]
            cache === nothing || (cache.valid = false)
        end
        p.shared_buffers.in_atmosphere[i] = now_inside
        p.shared_buffers.in_atmosphere_sample_t[i] = Float64(integrator.t)
    end
    # Notify only after the complete simultaneous mask is reconciled. Repeated
    # delivery of the same direction must not erase a newly computed plan.
    for i in eachindex(p.is_active)
        inside = p.shared_buffers.in_atmosphere[i]
        inside == previous_inside[i] && continue
        # Each guidance and control model whose scope names the spacecraft.
        guidance_models = p.args.guidance_model.guidance_effectors
        for j in _scope_members(p, :guidance, guidance_models, i)
            SimulationLifecycle.atmosphere_transition!(guidance_models[j], hook_state(integrator.u, integrator.p), p, integrator.t, i, inside)
        end
        control_models = p.args.control_model.control_effectors
        for j in _scope_members(p, :control, control_models, i)
            SimulationLifecycle.atmosphere_transition!(control_models[j], hook_state(integrator.u, integrator.p), p, integrator.t, i, inside)
        end
        _gate_transition!(integrator, i, inside)
    end
    return nothing
end

# Internal convenience for focused passage tests and existing private callers.
# Production wraps the complete original callback set after assembly.
function get_edg_heat_callback(num_sats::Int; drag_callback=nothing)
    callback = drag_callback
    if callback !== nothing && !(callback isa VectorContinuousCallback)
        callback = VectorContinuousCallback(callback.condition, callback.affect!, num_sats;
            save_positions=callback.save_positions)
    end
    original = callback === nothing ? CallbackSet() : CallbackSet(callback)
    return _edg_observe_heat_callbacks(original, num_sats)
end

function get_drag_state_callback(num_sats::Int; entry_target::Int=0)
    condition!(out, u, t, integrator) = begin
        u = state_view(u, integrator.p)
        @inbounds for i in 1:num_sats
            alt = norm(CallbackServices._state_position_ii(u, i)) - integrator.p.args.environment_model.planet.Rp_e
            out[i] = alt - integrator.p.args.environment_model.EI*1e3 # Positive when above the atmosphere, negative when in the atmosphere
        end
    end
    function affect_events!(integrator, events)
        if all(iszero, events)
            if applicable(DiffEqBase.derivative_discontinuity!, integrator, false)
                DiffEqBase.derivative_discontinuity!(integrator, false)
            end
            return nothing
        end
        # When an entry limit is enabled, this is also its root. Two continuous
        # callbacks for the same interface can repeatedly relocate an exit at
        # the current time, reducing the next step to zero. Count entries first,
        # preserving the old entry-before-phase-update ordering, on one mask.
        if entry_target > 0
            for idx in eachindex(events)
                events[idx] < 0 && _record_atmosphere_entry!(integrator, idx, entry_target)
            end
        end
        _refresh_crossing_atmosphere_flags!(integrator, events)
        _apply_active_phase_solver_settings!(integrator)
        for idx in eachindex(events)
            direction = events[idx]
            if direction > 0
                if callback_verbose(integrator)
                    println("Switching to space integration at time $(integrator.t) seconds!")
                end
                schedule_event_driven_thruster_controls!(integrator, idx)
            elseif direction < 0 && callback_verbose(integrator)
                println("Switching to atmosphere integration at time $(integrator.t) seconds!")
            end
        end
        return nothing
    end

    return VectorContinuousCallback(condition!, affect_events!, num_sats)
end

# Ball-joint quaternions in `joint_q` stay on the unit sphere with the attitude quaternion. The
# articulated dynamics normalize on use, so this is bookkeeping, not a requirement.
function _project_ball_joint_quaternions!(joint_q, tree)
    @inbounds for b in 2:tree.nb
        tree.jtype[b] === :ball || continue
        o = tree.qoff[b]
        n = sqrt(joint_q[o]^2 + joint_q[o + 1]^2 + joint_q[o + 2]^2 + joint_q[o + 3]^2)
        (isfinite(n) && n > 0.0) || continue
        for k in 0:3
            joint_q[o + k] /= n
        end
    end
    return nothing
end

function get_quaternion_projection_callback(num_sats::Int, args::SimulationConfiguration)
    correction_tol = max(32 * eps(Float64), args.integration_tolerances.abstol_quaternion)
    condition(u, t, integrator) = begin
        p = integrator.p
        u = state_view(u, p)
        @inbounds for i in 1:num_sats
            if p.is_active[i]
                return true
            end
        end
        return false
    end

    function affect!(integrator)
        p = integrator.p
        u = state_view(integrator)
        corrected = false
        @inbounds for i in 1:num_sats
            if !p.is_active[i] || p.shared_buffers.external_owner[i] != 0
                continue
            end
            if p.shared_buffers.articulated_present[]
                art = p.shared_buffers.articulated_runtimes[i]
                art === nothing || _project_ball_joint_quaternions!(u.sc[i].joint_q, art.tree)
            end
            q = CallbackServices._state_quaternion(u, i)
            q === nothing && continue
            qnorm2 = dot(q, q)
            if !(isfinite(qnorm2) && qnorm2 > eps(Float64)) || abs(qnorm2 - 1.0) > correction_tol
                corrected = true
            end
            # Keep accepted-step attitude states on the unit-quaternion manifold.
            u.sc[i].q .= _simulation_model_module.project_unit_quaternion(q)
        end
        if corrected && callback_verbose(integrator)
            println("Quaternion projection applied at time $(integrator.t) seconds.")
        end
    end

    # No before/after saves: the projection runs on every accepted step, and
    # the step is saved once after the discrete callbacks have run, so the
    # stored state is the projected one the next step starts from. With the
    # DiscreteCallback default the solution held the pre- and post-projection
    # states of every step as well.
    return DiscreteCallback(
        condition,
        affect!;
        initialize=(cb, u, t, integrator) -> affect!(integrator),
        save_positions=(false, false)
    )
end

# Calibration happens before callback initialization. Arm deferred initial
# output here, after physical initializers and before either saver. Reinit and
# checkpoint segments get their own time/state/destinations; completed output
# arrays never alias the live caches.
function get_initial_force_output_callback(effectors::Tuple; solver_mode::Symbol=:tsit5)
    # These drivers initialize separate subsolves/backfilled output; they do
    # not guarantee an aero evaluation of this saved state before rearming.
    solver_mode in (:multirate, :gravity_backbone_split, :symplectic) && return nothing
    # Native aero models (including mesh and scaled wrappers) are implicit.
    # A custom explicit atmospheric partition needs both-part completion
    # tracking; preserve that unsupported path instead of publishing early.
    if solver_mode === :split_imex && any(model ->
            _simulation_model_module.environment_requirements(model).atmosphere &&
            _simulation_model_module.solver_partition(model) !== :implicit, effectors)
        return nothing
    end
    # Honor the sampling contract, including wrappers and mesh aerodynamics.
    any(model -> _simulation_model_module.environment_requirements(model).atmosphere,
        effectors) || return nothing
    function initialize(cb, u, t, integrator)
        p = integrator.p
        cache = p.save_cache
        CallbackServices._initialize_save_cache_buffers!(p)
        empty!(cache.initial_force_output_destinations)
        cache.initial_force_output_time[] = Float64(t)
        cache.initial_force_output_state[] = nothing
        cache.initial_force_output_pending[] = true
        return nothing
    end
    return DiscreteCallback((u, t, integrator) -> false, integrator -> nothing;
        initialize=initialize, save_positions=(false, false))
end

# Keep the table's cadence independent of checkpoint segments AND of later
# mission extensions. Scalar SavingCallback ranges choose a new origin per
# segment; stop-based floating ranges can also change a tick's representation.
function _segment_output_times(origin::Float64, start::Float64, stop::Float64,
    rate::Float64; horizon::Float64=stop)
    isfinite(rate) && rate > 0.0 || throw(ArgumentError("output interval must be finite and positive"))
    isfinite(origin) && isfinite(start) && isfinite(stop) && isfinite(horizon) &&
        origin <= start <= stop <= horizon || throw(ArgumentError(
            "output segment requires finite forward times with origin <= start <= stop <= horizon"))
    start == stop && return Float64[start]
    rate >= eps(max(abs(origin), abs(horizon))) || throw(ArgumentError(
        "output interval is too small for distinct Float64 epochs at the mission clock scale"))
    approximate_index = (stop - origin) / rate
    isfinite(approximate_index) && approximate_index < Float64(typemax(Int) - 2) ||
        throw(ArgumentError("output grid exceeds the representable integer index domain"))
    # Indexed ranges preserve the same simple-decimal epochs across lengths.
    # The quotient is only an initial guess: e.g. .3/.1 rounds below three.
    tick(k) = last(range(origin; step=rate, length=k + 1))
    last_index = max(0, floor(Int, approximate_index))
    while last_index > 0 && tick(last_index) > stop
        last_index -= 1
    end
    while tick(last_index + 1) <= stop
        tick(last_index + 1) > tick(last_index) || throw(ArgumentError(
            "output cadence produces repeated Float64 epochs"))
        last_index += 1
    end
    first_index = clamp(floor(Int, (start - origin) / rate), 0, last_index + 1)
    while first_index > 0 && tick(first_index - 1) >= start
        first_index -= 1
    end
    while first_index <= last_index && tick(first_index) < start
        first_index += 1
    end
    times = Float64[start]
    for k in first_index:last_index
        # Define each epoch by its own index, independent of any other range
        # length. No mission-prefix allocation or prefix-stability assumption.
        t = tick(k)
        (t == start || t == stop) && continue
        t > times[end] && t <= stop || throw(ArgumentError(
            "output cadence does not produce ordered distinct Float64 epochs"))
        push!(times, t)
    end
    stop > start && push!(times, stop)
    return times
end

# Event-output assembly keeps this stable handle, not the inner SavingAffect
# that initialization replaces. Resolve the live inner saver at every event.
struct _RunClockSavingAffect{C}
    callback::Base.RefValue{C}
end
(affect::_RunClockSavingAffect)(integrator) = affect.callback[].affect!(integrator)
_is_saving_affect(::Any) = false
_is_saving_affect(::Union{DiffEqCallbacks.SavingAffect, _RunClockSavingAffect}) = true
_current_saving_affect(affect) = affect
_current_saving_affect(affect::_RunClockSavingAffect) = affect.callback[].affect!

function _run_clock_saving_callback(save_func, saved_values, rate::Float64)
    make_segment(times) = SavingCallback(save_func, saved_values; saveat=times,
        save_everystep=false, save_start=true, save_end=false)
    segment = Ref(make_segment(Float64[]))
    function initialize(cb, u, t, integrator)
        origin, horizon, _ = _periodic_run_clock(integrator.p)
        start = Float64(t)
        stop = hasproperty(integrator.p, :shared_buffers) ?
            integrator.p.shared_buffers.solve_segment_end_time[] : NaN
        # The engine sets the segment end before every solve; a stale value from a
        # parameter set solved outside the engine falls back to the problem span.
        isfinite(stop) && stop >= start || (stop = Float64(last(integrator.sol.prob.tspan)))
        isfinite(origin) || (origin = start)
        isfinite(horizon) || (horizon = stop)
        segment[] = make_segment(_segment_output_times(origin, start, stop, rate; horizon))
        # Fresh public instances reset each segment's heap/counter without
        # touching SavingCallback's private scalar/vector cache fields.
        segment[].initialize(segment[], u, t, integrator)
        return nothing
    end
    return DiscreteCallback((u, t, integrator) -> true, _RunClockSavingAffect(segment);
        initialize=initialize, save_positions=(false, false))
end

function get_data_saving_callback(
    num_sats::Int,
    args::SimulationConfiguration,
    save_fields,
    saved_values=nothing
)
    saved_values = isnothing(saved_values) ? SavedValues(Float64, SaveData) : saved_values
    function save_func(u, t, integrator)
        u = state_view(u, integrator.p)
        return _save_snapshot(save_fields, u, t, integrator)
    end
    data_rate = args.mission_configuration.data_rate
    data_rate > 0.0 || throw(ArgumentError("mission_configuration.data_rate must be > 0.0, got $data_rate."))
    return _run_clock_saving_callback(save_func, saved_values, Float64(data_rate))
end

"""
    TrajectoryRecorder(args; data_rate=args.mission_configuration.data_rate, save_fields=nothing)

Preallocated fixed-cadence recorder for large constellation output.

The recorder preserves the same `SaveField` payload as the existing
fixed-cadence `SavingCallback`, but stores built-in fields in typed arrays
during the solve instead of retaining one `SaveData` dictionary per sample.
Attach it with [`get_trajectory_recorder_callback`](@ref) and run with
`return_solution=false` when the caller needs fixed-cadence output but not a
full `ODESolution` history.
"""
mutable struct TrajectoryRecorder
    t::Vector{Float64}
    save_fields::Vector{SaveField}
    storage::Dict{Symbol, Any}
    fallback::Dict{Symbol, Vector{Any}}
    direct_fields::Set{Symbol}
    fused_default_fields::Bool
    count::Int
    num_sats::Int
    data_rate::Float64
end

@inline function _trajectory_recorder_capacity(args::SimulationConfiguration, data_rate::Float64)::Int
    data_rate > 0.0 || throw(ArgumentError("TrajectoryRecorder data_rate must be > 0.0, got $data_rate."))
    return max(2, ceil(Int, args.mission_configuration.mission_time / data_rate) + 2)
end

function TrajectoryRecorder(
    args::SimulationConfiguration;
    data_rate::Real=args.mission_configuration.data_rate,
    capacity::Union{Nothing, Integer}=nothing,
    save_fields=nothing,
)
    n_sats = length(args.dynamics_model.spacecraft)
    n_sats > 0 || throw(ArgumentError("TrajectoryRecorder requires at least one spacecraft."))
    rate = Float64(data_rate)
    isfinite(rate) && rate > 0.0 || throw(ArgumentError("TrajectoryRecorder data_rate must be finite and > 0.0, got $data_rate."))
    cap = capacity === nothing ? _trajectory_recorder_capacity(args, rate) : Int(capacity)
    cap > 0 || throw(ArgumentError("TrajectoryRecorder capacity must be > 0, got $cap."))
    fields = _resolve_save_fields(save_fields, args)
    use_builtin_fillers = isnothing(save_fields)
    storage = Dict{Symbol, Any}()
    fallback = Dict{Symbol, Vector{Any}}()
    direct_fields = Set{Symbol}()
    for field in fields
        n_comp = use_builtin_fillers ? _trajectory_builtin_components(field.name) : 0
        if field.per_satellite && n_comp == 1
            storage[field.name] = Matrix{Float64}(undef, n_sats, cap)
            push!(direct_fields, field.name)
        elseif field.per_satellite && n_comp > 1
            storage[field.name] = Array{Float64, 3}(undef, n_comp, n_sats, cap)
            push!(direct_fields, field.name)
        else
            fallback[field.name] = Vector{Any}(undef, cap)
        end
    end
    return TrajectoryRecorder(
        Vector{Float64}(undef, cap),
        fields,
        storage,
        fallback,
        direct_fields,
        use_builtin_fillers,
        0,
        n_sats,
        rate,
    )
end

@inline function _trajectory_builtin_components(name::Symbol)::Int
    name === :position && return 3
    name === :velocity && return 3
    name === :wind && return 3
    name === :drag && return 3
    name === :lift && return 3
    name === :cross && return 3
    name === :quaternion && return 4
    name === :altitude && return 1
    name === :latitude_deg && return 1
    name === :longitude_deg && return 1
    name === :mass && return 1
    name === :periapsis_altitude && return 1
    name === :heat_rate && return 1
    name === :heat_load && return 1
    return 0
end

function _grow_trajectory_recorder!(rec::TrajectoryRecorder)::Nothing
    old_cap = length(rec.t)
    new_cap = max(old_cap + 1, 2 * old_cap)
    new_t = Vector{Float64}(undef, new_cap)
    if rec.count > 0
        idx = 1:rec.count
        new_t[idx] .= @view rec.t[idx]
    end
    rec.t = new_t
    for (name, data) in rec.storage
        if data isa Matrix{Float64}
            grown = Matrix{Float64}(undef, size(data, 1), new_cap)
            rec.count > 0 && (grown[:, 1:rec.count] .= @view data[:, 1:rec.count])
            rec.storage[name] = grown
        elseif data isa Array{Float64, 3}
            grown = Array{Float64, 3}(undef, size(data, 1), size(data, 2), new_cap)
            rec.count > 0 && (grown[:, :, 1:rec.count] .= @view data[:, :, 1:rec.count])
            rec.storage[name] = grown
        end
    end
    for (name, data) in rec.fallback
        grown = Vector{Any}(undef, new_cap)
        rec.count > 0 && (grown[1:rec.count] .= @view data[1:rec.count])
        rec.fallback[name] = grown
    end
    return nothing
end

"""
    reset_trajectory_recorder!(rec)

Reset `rec` so it can be reused for another solve without reallocating its
storage.
"""
function reset_trajectory_recorder!(rec::TrajectoryRecorder)::TrajectoryRecorder
    rec.count = 0
    return rec
end

@inline function _trajectory_scalar_storage(rec::TrajectoryRecorder, name::Symbol)::Matrix{Float64}
    return rec.storage[name]::Matrix{Float64}
end

@inline function _trajectory_vector_storage(rec::TrajectoryRecorder, name::Symbol)::Array{Float64, 3}
    return rec.storage[name]::Array{Float64, 3}
end

@inline function _record_vector3!(storage::Array{Float64, 3}, sat_idx::Int, sample_idx::Int, value)
    storage[1, sat_idx, sample_idx] = value[1]
    storage[2, sat_idx, sample_idx] = value[2]
    storage[3, sat_idx, sample_idx] = value[3]
    return nothing
end

function _record_default_save_fields_fused!(
    rec::TrajectoryRecorder,
    u,
    t,
    integrator,
    sample_idx::Int,
)::Nothing
    p = integrator.p
    args = p.args
    planet = args.environment_model.planet
    ephemerides_model = args.environment_model.ephemerides_model
    t_float = Float64(t)
    et = p.shared_buffers.et_start[] + t_float

    position_storage = _trajectory_vector_storage(rec, :position)
    velocity_storage = _trajectory_vector_storage(rec, :velocity)
    wind_storage = _trajectory_vector_storage(rec, :wind)
    drag_storage = _trajectory_vector_storage(rec, :drag)
    lift_storage = _trajectory_vector_storage(rec, :lift)
    cross_storage = _trajectory_vector_storage(rec, :cross)

    altitude_storage = _trajectory_scalar_storage(rec, :altitude)
    latitude_storage = _trajectory_scalar_storage(rec, :latitude_deg)
    longitude_storage = _trajectory_scalar_storage(rec, :longitude_deg)
    mass_storage = _trajectory_scalar_storage(rec, :mass)
    periapsis_storage = _trajectory_scalar_storage(rec, :periapsis_altitude)
    heat_rate_storage = _trajectory_scalar_storage(rec, :heat_rate)
    heat_load_storage = _trajectory_scalar_storage(rec, :heat_load)

    quaternion_storage = :quaternion in rec.direct_fields ?
        _trajectory_vector_storage(rec, :quaternion) : nothing

    winds = p.shared_buffers.winds
    drag_cache = p.save_cache.drag_cache
    lift_cache = p.save_cache.lift_cache
    cross_cache = p.save_cache.cross_cache
    shared_heat_rates = p.shared_buffers.heat_rates
    zero_vec = SVector{3, Float64}(0.0, 0.0, 0.0)

    @inbounds for sat_idx in 1:rec.num_sats
        pos = CallbackServices._state_position_ii(u, sat_idx)
        vel = CallbackServices._state_velocity_ii(u, sat_idx)
        _record_vector3!(position_storage, sat_idx, sample_idx, pos)
        _record_vector3!(velocity_storage, sat_idx, sample_idx, vel)

        rp, _ = _planet_fixed_state_at_et(pos, vel, planet, ephemerides_model, p.shared_buffers, et)
        latlong = rtolatlong(rp, planet, ephemerides_model)
        altitude_storage[sat_idx, sample_idx] = latlong[1]
        latitude_storage[sat_idx, sample_idx] = rad2deg(latlong[2])
        longitude_storage[sat_idx, sample_idx] = rad2deg(latlong[3])

        mass_storage[sat_idx, sample_idx] = CallbackServices._state_mass_kg(u, args, sat_idx)
        _record_vector3!(wind_storage, sat_idx, sample_idx, sat_idx <= length(winds) ? winds[sat_idx] : zero_vec)
        _record_vector3!(drag_storage, sat_idx, sample_idx, sat_idx <= length(drag_cache) ? drag_cache[sat_idx] : zero_vec)
        _record_vector3!(lift_storage, sat_idx, sample_idx, sat_idx <= length(lift_cache) ? lift_cache[sat_idx] : zero_vec)
        _record_vector3!(cross_storage, sat_idx, sample_idx, sat_idx <= length(cross_cache) ? cross_cache[sat_idx] : zero_vec)

        oe = rvtoorbitalelement(pos, vel, planet)
        periapsis_storage[sat_idx, sample_idx] = oe[1] * (1.0 - oe[2]) - planet.Rp_e

        rates = if hasproperty(u, :sc)
            _compute_stage_heat_rates!(p, u.sc[sat_idx], sat_idx, t_float; use_buffered_density=false)
        elseif sat_idx <= length(shared_heat_rates)
            shared_heat_rates[sat_idx]
        else
            nothing
        end
        heat_rate_storage[sat_idx, sample_idx] =
            rates !== nothing && !isempty(rates) ? maximum(rates) : 0.0

        loads = CallbackServices._state_heat_loads(u, args, sat_idx)
        heat_load_storage[sat_idx, sample_idx] = isempty(loads) ? 0.0 : maximum(loads)

        if quaternion_storage !== nothing
            q = CallbackServices._state_quaternion(u, sat_idx)
            q === nothing && throw(ArgumentError("Quaternion save field requires orientation state."))
            quaternion_storage[1, sat_idx, sample_idx] = q[1]
            quaternion_storage[2, sat_idx, sample_idx] = q[2]
            quaternion_storage[3, sat_idx, sample_idx] = q[3]
            quaternion_storage[4, sat_idx, sample_idx] = q[4]
        end
    end

    # These views point only at this sample's columns. Later cache writes do
    # not alias them; a single post-RHS publication finishes the initial row.
    if p.save_cache.initial_force_output_pending[] &&
            t_float == p.save_cache.initial_force_output_time[]
        _register_initial_force_output!(@view(drag_storage[:, :, sample_idx]), :drag, u, t, p)
        _register_initial_force_output!(@view(lift_storage[:, :, sample_idx]), :lift, u, t, p)
        _register_initial_force_output!(@view(cross_storage[:, :, sample_idx]), :cross, u, t, p)
    end

    return nothing
end

"""
    record_trajectory_sample!(rec, u, t, integrator)

Append one sample from the solver state `u` into `rec`.
"""
function record_trajectory_sample!(rec::TrajectoryRecorder, u, t, integrator)::Nothing
    u = state_view(u, integrator.p)
    rec.count == length(rec.t) && _grow_trajectory_recorder!(rec)
    sample_idx = rec.count + 1
    rec.t[sample_idx] = Float64(t)
    if rec.fused_default_fields
        _record_default_save_fields_fused!(rec, u, t, integrator, sample_idx)
    end
    # Default fields added by extensions still need their own getter. Explicit
    # save_fields also use this path, including overrides of built-in names.
    for field in rec.save_fields
        if haskey(rec.fallback, field.name)
            rec.fallback[field.name][sample_idx] = field.getter(u, t, integrator)
        end
    end
    rec.count = sample_idx
    return nothing
end

"""
    get_trajectory_recorder_callback(rec)

Return a `SavingCallback` that records into `rec` at `rec.data_rate` seconds.
Use this as an `extra_callbacks` entry in `run_simulation`.

On ordinary first-order solver paths, initial aerodynamic forces are filled
from the first actual RHS evaluation of the saved initial state, after
callbacks have initialized. Split IMEX is supported when all atmospheric
effectors are in its implicit partition. The separate multirate and gravity
backbone drivers retain their existing output behavior. This does not query models again. If no matching evaluation occurs
(for example, initialization aborts or a later custom initializer changes the
state), those initial force entries remain `NaN`, meaning unavailable.
"""
function get_trajectory_recorder_callback(rec::TrajectoryRecorder)
    saved_values = SavedValues(Float64, Nothing)
    save_func = (u, t, integrator) -> begin
        record_trajectory_sample!(rec, u, t, integrator)
        return nothing
    end
    return SavingCallback(save_func, saved_values; saveat=rec.data_rate, save_everystep=false)
end

# A continuous event truncates the accepted step. Its effect can change the
# state or the RHS, after which the integrator's live interpolant no longer
# describes the portion before the event. Drain strictly earlier output times
# while that interpolant still belongs to the incoming trajectory. The ordinary
# saving callback retains ownership of a sample exactly at the event time.
function _save_before_continuous_event!(savers, integrator)
    for affect in savers
        saver = _current_saving_affect(affect)
        while !isempty(saver.saveat) &&
                integrator.tdir * first(saver.saveat) < integrator.tdir * integrator.t
            t = pop!(saver.saveat)
            DiffEqBase.addsteps!(integrator)
            u = integrator(t)
            value = saver.save_func(u, t, integrator)
            saver.saveiter += 1
            k = saver.saveiter
            if k <= length(saver.saved_values.t)
                saver.saved_values.t[k] = t
                saver.saved_values.saveval[k] = value
            else
                push!(saver.saved_values.t, t)
                push!(saver.saved_values.saveval, value)
            end
        end
    end
    return nothing
end

# The run's callbacks, in the same order as `CallbackSet(callbacks...)`, with
# the continuous callbacks in a tuple and the discrete ones in a vector. That
# constructor splits its arguments by recursing once per callback and compiles a
# method for every suffix of their types, so its compile time grows with the
# square of the callback count: 556 s of a 565 s compile for a run with 1033
# discrete callbacks, one per spacecraft's periodic controller. A tuple of
# discrete callbacks also made every method that takes the set, and the solve
# itself, specific to the spacecraft count: a Mars campaign worker's first solve
# of 4+4 spacecraft compiled for 8.4 s more after a 1+1 solve. The solver
# receives the discrete callbacks in a vector anyway
# (`_DISCRETE_CALLBACK_TUPLE_LIMIT`).
function _callback_set(@nospecialize(callbacks))
    continuous, discrete = Any[], Any[]
    _split_callbacks!(continuous, discrete, callbacks)
    return CallbackSet(Tuple(continuous), discrete)
end

_split_callbacks!(continuous, discrete, ::Nothing) = nothing
_split_callbacks!(continuous, discrete, cb::DiffEqBase.AbstractContinuousCallback) = (push!(continuous, cb); nothing)
_split_callbacks!(continuous, discrete, cb::DiffEqBase.AbstractDiscreteCallback) = (push!(discrete, cb); nothing)
function _split_callbacks!(continuous, discrete, set::CallbackSet)
    append!(continuous, set.continuous_callbacks)
    append!(discrete, set.discrete_callbacks)
    return nothing
end
function _split_callbacks!(continuous, discrete, @nospecialize(callbacks::Union{Tuple, AbstractVector}))
    for cb in callbacks
        _split_callbacks!(continuous, discrete, cb)
    end
    return nothing
end

function _save_before_continuous_events(callbacks::CallbackSet, savers)
    (isempty(savers) || isempty(callbacks.continuous_callbacks)) && return callbacks
    wrap_effect(::Nothing) = nothing
    wrap_effect(effect!) = (integrator, event...) -> begin
        _save_before_continuous_event!(savers, integrator)
        effect!(integrator, event...)
    end
    continuous = map(callbacks.continuous_callbacks) do cb
        # Lifecycle hooks receive their original callback, as they may inspect
        # or invoke its affect object. Preserve every other callback option.
        initialize = (wrapped, u, t, i) -> cb.initialize(cb, u, t, i)
        finalize = (wrapped, u, t, i) -> cb.finalize(cb, u, t, i)
        if cb isa ContinuousCallback
            options = (; (name => getfield(cb, name) for name in fieldnames(typeof(cb))
                if name ∉ (:condition, :affect!, :affect_neg!, :initialize, :finalize))...)
            ContinuousCallback(cb.condition, wrap_effect(cb.affect!), wrap_effect(cb.affect_neg!);
                initialize, finalize, options...)
        else
            options = (; (name => getfield(cb, name) for name in fieldnames(typeof(cb))
                if name ∉ (:condition, :affect!, :len, :initialize, :finalize))...)
            VectorContinuousCallback(cb.condition, wrap_effect(cb.affect!), cb.len;
                initialize, finalize, options...)
        end
    end
    return CallbackSet(continuous, callbacks.discrete_callbacks)
end

"""Return a view of the recorded sample times."""
trajectory_times(rec::TrajectoryRecorder) = @view rec.t[1:rec.count]

"""Return a view of one preallocated field by `SaveField.name`."""
function trajectory_field(rec::TrajectoryRecorder, name::Symbol)
    if haskey(rec.storage, name)
        data = rec.storage[name]
        if data isa Matrix{Float64}
            return @view data[:, 1:rec.count]
        elseif data isa Array{Float64, 3}
            return @view data[:, :, 1:rec.count]
        end
    elseif haskey(rec.fallback, name)
        return @view rec.fallback[name][1:rec.count]
    end
    throw(KeyError(name))
end

"""Return a `(3, num_sats, samples)` view of recorded inertial positions."""
trajectory_positions(rec::TrajectoryRecorder) = trajectory_field(rec, :position)

"""Return a `(3, num_sats, samples)` view of recorded inertial velocities."""
trajectory_velocities(rec::TrajectoryRecorder) = trajectory_field(rec, :velocity)

"""Return a `(num_sats, samples)` view of recorded spacecraft masses."""
trajectory_masses(rec::TrajectoryRecorder) = trajectory_field(rec, :mass)

function _trajectory_saved_field(rec::TrajectoryRecorder, field::SaveField, sample_idx::Int)
    if haskey(rec.storage, field.name)
        data = rec.storage[field.name]
        if data isa Matrix{Float64}
            values = Vector{Float64}(undef, rec.num_sats)
            @inbounds for sat_idx in 1:rec.num_sats
                values[sat_idx] = data[sat_idx, sample_idx]
            end
            return values
        elseif data isa Array{Float64, 3}
            n_comp = size(data, 1)
            if n_comp == 3
                values = Vector{SVector{3, Float64}}(undef, rec.num_sats)
                @inbounds for sat_idx in 1:rec.num_sats
                    values[sat_idx] = SVector{3, Float64}(
                        data[1, sat_idx, sample_idx],
                        data[2, sat_idx, sample_idx],
                        data[3, sat_idx, sample_idx],
                    )
                end
                return values
            elseif n_comp == 4
                values = Vector{SVector{4, Float64}}(undef, rec.num_sats)
                @inbounds for sat_idx in 1:rec.num_sats
                    values[sat_idx] = SVector{4, Float64}(
                        data[1, sat_idx, sample_idx],
                        data[2, sat_idx, sample_idx],
                        data[3, sat_idx, sample_idx],
                        data[4, sat_idx, sample_idx],
                    )
                end
                return values
            end
        end
    end
    return rec.fallback[field.name][sample_idx]
end

"""
    trajectory_save_data(rec)

Materialize the recorded samples as the same `Vector{SaveData}` shape produced
by the existing fixed-cadence saver. This conversion allocates at the output
boundary; it is not used during the solve.
"""
function trajectory_save_data(rec::TrajectoryRecorder)::Vector{SaveData}
    snapshots = Vector{SaveData}(undef, rec.count)
    @inbounds for sample_idx in 1:rec.count
        snapshot = SaveData()
        for field in rec.save_fields
            snapshot[field.name] = _trajectory_saved_field(rec, field, sample_idx)
        end
        snapshots[sample_idx] = snapshot
    end
    return snapshots
end
