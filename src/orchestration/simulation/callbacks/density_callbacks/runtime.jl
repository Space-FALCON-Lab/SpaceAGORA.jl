@inline function _extract_pos_vel(x)
    return SVector{3, Float64}(x[1], x[2], x[3]), SVector{3, Float64}(x[4], x[5], x[6])
end

@inline function _extract_mass_kg(x)::Float64
    if hasproperty(x, :mass)
        return Float64(x[7])
    end
    return length(x) >= 7 ? Float64(x[7]) : NaN
end

@inline function _write_density_buffers!(
    p,
    sat_idx::Int,
    rho::Float64,
    T::Float64,
    wind_vec::SVector{3, Float64},
    t::Float64=p.shared_buffers.current_time[],
)
    if sat_idx <= length(p.shared_buffers.densities)
        p.shared_buffers.densities[sat_idx] = rho
    end
    if sat_idx <= length(p.shared_buffers.temperatures)
        p.shared_buffers.temperatures[sat_idx] = T
    end
    if sat_idx <= length(p.shared_buffers.winds)
        # `EnvironmentModel.wind = false` stores zero wind whatever the query
        # returned (a native GRAM query with wind=false returns nominal winds).
        p.shared_buffers.winds[sat_idx] = EnvironmentModels._environment_wind(p, wind_vec)
    end
    if sat_idx <= length(p.shared_buffers.density_sample_t)
        p.shared_buffers.density_sample_t[sat_idx] = t
    end
    return nothing
end

@inline function _write_density_time_buffers!(p, num_sats::Int, t::Float64)::Nothing
    times = p.shared_buffers.density_sample_t
    limit = min(num_sats, length(times))
    @inbounds for sat_idx in 1:limit
        times[sat_idx] = t
    end
    return nothing
end

@inline function _density_segment_end_t(p, t::Float64, cache_cfg)::Float64
    segment_end_t = p.shared_buffers.solve_segment_end_time[]
    if isfinite(segment_end_t) && segment_end_t > t
        return segment_end_t
    end
    mission_end_t = Float64(p.args.mission_configuration.mission_time)
    if isfinite(mission_end_t) && mission_end_t > t
        return mission_end_t
    end
    return t + cache_cfg.orbit_horizon_s
end

@inline function _stage_environment_kinematics(x, p, t::Float64)
    pos_ii, vel_ii = _extract_pos_vel(x)
    planet_frame = CallbackServices.sample_planet_frame(x, p, 1, t)
    return (
        l_pi=planet_frame.l_pi,
        pos_ii=pos_ii,
        vel_ii=vel_ii,
        pos_pp=planet_frame.pos_pp,
        vel_pp=planet_frame.vel_pp,
        alt=planet_frame.alt_m,
        lat=planet_frame.lat_rad,
        lon=planet_frame.lon_rad,
    )
end

@inline function _buffered_stage_environment_state(x, p, sat_idx::Int, t::Float64)
    kin = _stage_environment_kinematics(x, p, t)
    atmosphere = CallbackServices.sample_buffered_atmosphere(x, p, sat_idx, t)
    return merge(kin, (rho=atmosphere.rho_kg_m3, T=atmosphere.temperature_k, wind=atmosphere.wind_pp))
end

# The mean-density sample; `_density_state_from_kinematics!` below applies the
# opt-in GRAM perturbation factor on top of it.
function _density_state_from_kinematics_mean!(
    p,
    sat_idx::Int,
    pos_ii::SVector{3, Float64},
    vel_ii::SVector{3, Float64},
    current_mass_kg::Float64,
    alt::Float64,
    lat::Float64,
    lon::Float64,
    t::Float64,
    density_model,
    cache_cfg,
    stats_enabled::Bool,
    target_include_j2::Bool,
    caches::Vector{Union{Nothing, GramTrackCache}}
)::Tuple{Float64, Float64, SVector{3, Float64}}
    rho, T, wind_vec = _density_state_from_kinematics_unmasked!(
        p, sat_idx, pos_ii, vel_ii, current_mass_kg, alt, lat, lon, t,
        density_model, cache_cfg, stats_enabled, target_include_j2, caches,
    )
    return rho, T, EnvironmentModels._environment_wind(p, wind_vec)
end

function _density_state_from_kinematics_unmasked!(
    p,
    sat_idx::Int,
    pos_ii::SVector{3, Float64},
    vel_ii::SVector{3, Float64},
    current_mass_kg::Float64,
    alt::Float64,
    lat::Float64,
    lon::Float64,
    t::Float64,
    density_model,
    cache_cfg,
    stats_enabled::Bool,
    target_include_j2::Bool,
    caches::Vector{Union{Nothing, GramTrackCache}}
)::Tuple{Float64, Float64, SVector{3, Float64}}
    # Per-pass exponential density keyed to the simulated pass: the profile
    # replaces only the density, and only where a profile applies; temperature,
    # wind and every other altitude and pass come from the fallback model
    # through the unchanged path below.
    if density_model isa EnvironmentModels.PassKeyedExponentialAtmosphereModel
        rho_fb, T_fb, wind_fb = _density_state_from_kinematics_unmasked!(
            p, sat_idx, pos_ii, vel_ii, current_mass_kg, alt, lat, lon, t, density_model.fallback,
            cache_cfg, stats_enabled, target_include_j2, caches)
        (hasproperty(p, :orbit_counter) && sat_idx <= length(p.orbit_counter)) || return rho_fb, T_fb, wind_fb
        rho_pass = EnvironmentModels.pass_exponential_density(
            density_model, alt, pos_ii, vel_ii, Int(p.orbit_counter[sat_idx]), Float64(p.args.environment_model.planet.μ))
        rho_used = rho_pass === nothing ? rho_fb : rho_pass
        _log_pass_density(p, sat_idx, t, alt, vel_ii, rho_used, rho_fb)
        return rho_used, T_fb, wind_fb
    end
    # Flight-density replay keyed to the simulated pass (orbit counter) and leg
    # (sign of the simulated radial velocity), not to the flight clock.
    if density_model isa EnvironmentModels.TabulatedFlightAtmosphereModel && !isempty(density_model.pass_number) &&
       hasproperty(p, :orbit_counter) && sat_idx <= length(p.orbit_counter)
        counter = Int(p.orbit_counter[sat_idx])
        outbound = if density_model.leg_rule === :flown_clock
            j = EnvironmentModels.tabulated_flight_pass_index(density_model, counter)
            t >= density_model.pass_peri_el_s[j]
        else
            pos_ii[1] * vel_ii[1] + pos_ii[2] * vel_ii[2] + pos_ii[3] * vel_ii[3] >= 0.0
        end
        rho, T, wind = EnvironmentModels.tabulated_flight_density_pass_keyed(density_model, alt, counter, outbound)
        _log_pass_density(p, sat_idx, t, alt, vel_ii, rho, rho)
        return rho, T, wind
    end
    env = _callback_env_config(p)
    # Vacuum-predicted GRAM density cache: interpolate from a pre-built spline on
    # log(ρ) along the drag-free trajectory.  Only active inside the atmosphere
    # (in_atmosphere flag) to avoid wasteful builds during coast arcs.
    # Native-free snapshots (grid and near-surface) enforce their spatial domain at every current
    # coordinate; a trajectory spline must not substitute a previously sampled atmosphere.
    if env.vacuum_gram_cache_enabled && !(density_model isa EnvironmentModels._NativeFreeSnapshotModel)
        in_atm = sat_idx <= length(p.shared_buffers.in_atmosphere) &&
                 p.shared_buffers.in_atmosphere[sat_idx]
        if in_atm
            vacuum_cache = _vacuum_gram_cache_for_sat!(p.shared_buffers.vacuum_gram_caches, sat_idx)
            return _query_vacuum_gram_cache!(
                vacuum_cache, density_model, p, pos_ii, vel_ii, alt, t,
                env.vacuum_gram_cache_npoints,
                env.vacuum_gram_cache_horizon_s,
                env.vacuum_gram_cache_deviation_m
            )
        end
    end

    if stats_enabled
        _gram_runtime_stats_update!(s -> begin
            s.density_calls += 1
        end)
    end

    if _gram_track_cache_enabled(cache_cfg, density_model)
        if stats_enabled
            _gram_runtime_stats_update!(s -> begin
                s.cache_enabled_calls += 1
            end)
        end
        cache_horizon_s, cache_alt_tol_m, cache_ang_tol_rad, cache_points = _gram_track_cache_profile(cache_cfg, p, alt)
        cache = _gram_density_cache_for_sat!(caches, sat_idx)
        seg = if stats_enabled
            seg0 = _gram_track_cache_segment(cache, t, env.gram_track_cache_ignore_time_window)
            if seg0 === nothing
                _gram_runtime_stats_update!(s -> begin
                    s.cache_misses += 1
                    s.miss_time_window += 1
                end)
                nothing
            else
                idx0, x0 = seg0
                alt_interp = _lerp(cache.alts[idx0], cache.alts[idx0 + 1], x0)
                lat_interp = _lerp_angle_rad(cache.lats[idx0], cache.lats[idx0 + 1], x0)
                lon_interp = _lerp_angle_rad(cache.lons[idx0], cache.lons[idx0 + 1], x0)
                alt_err = abs(alt - alt_interp)
                lat_err = _angdiff_rad(lat, lat_interp)
                lon_err = _angdiff_rad(lon, lon_interp)
                _gram_runtime_stats_update!(s -> begin
                    s.state_error_samples += 1
                    s.alt_err_abs_max_m = max(s.alt_err_abs_max_m, alt_err)
                    s.lat_err_abs_max_deg = max(s.lat_err_abs_max_deg, rad2deg(lat_err))
                    s.lon_err_abs_max_deg = max(s.lon_err_abs_max_deg, rad2deg(lon_err))
                    s.alt_err_abs_sum_m += alt_err
                    s.lat_err_abs_sum_deg += rad2deg(lat_err)
                    s.lon_err_abs_sum_deg += rad2deg(lon_err)
                end)
                if abs(alt - alt_interp) <= cache_alt_tol_m &&
                   _angdiff_rad(lat, lat_interp) <= cache_ang_tol_rad &&
                   _angdiff_rad(lon, lon_interp) <= cache_ang_tol_rad
                    _gram_runtime_stats_update!(s -> begin
                        s.cache_hits += 1
                    end)
                    seg0
                else
                    _gram_runtime_stats_update!(s -> begin
                        s.cache_misses += 1
                        s.miss_state_tolerance += 1
                    end)
                    nothing
                end
            end
        else
            _gram_track_cache_ready(cache, t, alt, lat, lon, cache_alt_tol_m, cache_ang_tol_rad, env.gram_track_cache_ignore_time_window)
        end
        if seg !== nothing
            idx, x = seg
            return _gram_track_cache_eval(cache, idx, x)
        end
        segment_end_t = _density_segment_end_t(p, t, cache_cfg)
        return _gram_track_cache_refresh!(
            cache,
            density_model,
            p,
            pos_ii,
            vel_ii,
            alt,
            lat,
            lon,
            t,
            cache_horizon_s,
            cache_points,
            cache_alt_tol_m,
            cache_ang_tol_rad,
            cache_cfg.transition_band_m,
            segment_end_t,
            target_include_j2,
            sat_idx,
            current_mass_kg
        )
    end

    if stats_enabled
        _gram_runtime_stats_update!(s -> begin
            s.direct_calls += 1
        end)
    end
    wind_on = EnvironmentModels._environment_wind_enabled(p)
    if _density_memo_eligible(p, density_model) && sat_idx <= length(p.shared_buffers.density_memos)
        return _density_memoized(p.shared_buffers.density_memos, sat_idx, density_model, alt, lat, lon, t, wind_on) do
            getDensity(density_model, alt, lat, lon, t, wind_on, p)
        end
    end
    return getDensity(density_model, alt, lat, lon, t, wind_on, p)
end

# Exact-input memo of one satellite's last native GRAM mean query. A stiff
# solver builds its finite-difference Jacobian with one RHS call per state
# column, and only the three position columns change the density inputs, so
# the rest would repeat a native call with bit-identical arguments; the density
# callback and forced re-evaluations also re-ask for the step-end point.
#
# Only a deterministic native GRAM mean is memoized: repeated identical queries
# must be able to return different values nowhere else on this path. Excluded:
#   - a history-dependent model (perturbed winds advance GRAM's random walk on
#     every update, so the same query returns different values);
#   - any installed SPACEAGORA_GRAM_DENSITY_PERTURBATION mode, whose naive_rhs
#     control reads the mean instance's state after its last update and so
#     needs every update to really happen;
#   - every model that is not native GRAM (cheap and pure, nothing to save, or
#     a cache/surrogate that handles reuse itself).
@inline function _density_memo_eligible(p, density_model)::Bool
    density_model isa EnvironmentModels.GRAMAtmosphereModel || return false
    hasproperty(p.shared_buffers, :density_memos) || return false
    EnvironmentModels.density_model_history_dependent(density_model) && return false
    return _installed_gram_perturbation_mode(p) === :off
end

# Return the stored result when the model and every input match bit for bit
# (`===`), otherwise call `compute()` and store its result. The slot is
# per satellite; a slot holds one immutable record, replaced as a whole.
function _density_memoized(compute, memos, sat_idx::Int, model, alt::Float64, lat::Float64,
                           lon::Float64, t::Float64, wind::Bool)::Tuple{Float64, Float64, SVector{3, Float64}}
    m = @inbounds memos[sat_idx]
    if m !== nothing && m.model === model && m.alt === alt && m.lat === lat &&
       m.lon === lon && m.t === t && m.wind === wind
        return m.rho, m.T, m.wind_vec
    end
    rho, T, wind_vec = compute()
    @inbounds memos[sat_idx] = DensityQueryMemo(model, alt, lat, lon, t, wind, rho, T, wind_vec)
    return rho, T, wind_vec
end

# The density the staged callback and every RHS-side atmosphere sample use: the
# model's mean state, times the opt-in GRAM perturbation factor when one is
# installed (gram_density_perturbation.jl). With no mode installed this returns
# the mean tuple itself, unchanged.
"""
    _density_state_from_kinematics!(p, sat_idx, pos_ii, vel_ii, mass_kg, alt, lat, lon, t,
                                    density_model, cache_cfg, stats_enabled,
                                    target_include_j2, caches) -> (rho, T, wind)

One spacecraft's atmosphere sample, through whichever GRAM cache is active,
with the opt-in GRAM density-perturbation factor applied when a mode is installed.
The returned wind is zero when the run's `EnvironmentModel.wind` is `false`
(see `EnvironmentModels._environment_wind_enabled`), including values served
from a track or look-ahead cache.
"""
function _density_state_from_kinematics!(
    p,
    sat_idx::Int,
    pos_ii::SVector{3, Float64},
    vel_ii::SVector{3, Float64},
    current_mass_kg::Float64,
    alt::Float64,
    lat::Float64,
    lon::Float64,
    t::Float64,
    density_model,
    cache_cfg,
    stats_enabled::Bool,
    target_include_j2::Bool,
    caches::Vector{Union{Nothing, GramTrackCache}}
)::Tuple{Float64, Float64, SVector{3, Float64}}
    rho, T, wind_vec = _density_state_from_kinematics_mean!(
        p, sat_idx, pos_ii, vel_ii, current_mass_kg, alt, lat, lon, t,
        density_model, cache_cfg, stats_enabled, target_include_j2, caches,
    )
    return _apply_gram_density_perturbation(p, sat_idx, t, alt, rho, T, wind_vec)
end

function _stage_environment_state(x, p, sat_idx::Int, t::Float64; write_buffers::Bool=true)
    kin = _stage_environment_kinematics(x, p, t)
    atmosphere = write_buffers ?
        CallbackServices.sample_buffered_atmosphere(x, p, sat_idx, t) :
        CallbackServices.sample_atmosphere(x, p, sat_idx, t; write_buffers=false)
    return merge(kin, (rho=atmosphere.rho_kg_m3, T=atmosphere.temperature_k, wind=atmosphere.wind_pp))
end

# Opt-in diagnostic (SPACEAGORA_PASS_DENSITY_LOG=<csv>), written by the
# pass-keyed exponential density only: one row per density evaluation below
# 300 km with the time, pass counter, altitude, inertial speed, the density
# used, the fallback model's density at the same state, and the magnitude of
# the aerodynamic force stored by the PREVIOUS right-hand-side evaluation
# (aero runs after the density sample inside one RHS call, so a row's force
# belongs to the row before it). Evaluations include solver stages and
# rejected steps. Off unless the variable is set.
const _PASS_LOG_IO = Ref{Union{Nothing, IO}}(nothing)
const _PASS_LOG_STATE = Ref(0)   # 0 unchecked, 1 off, 2 on
const _PASS_LOG_LOCK = ReentrantLock()

function _pass_log_io()
    _PASS_LOG_STATE[] == 1 && return nothing
    if _PASS_LOG_STATE[] == 0
        path = get(ENV, "SPACEAGORA_PASS_DENSITY_LOG", "")
        if isempty(path)
            _PASS_LOG_STATE[] = 1
            return nothing
        end
        io = open(path, "w")
        println(io, "t_s,orbit_counter,alt_m,speed_mps,rho_used_kgm3,rho_fallback_kgm3,prev_drag_force_n")
        atexit(() -> close(io))
        _PASS_LOG_IO[] = io
        _PASS_LOG_STATE[] = 2
    end
    return _PASS_LOG_IO[]
end

function _log_pass_density(p, i::Int, t::Float64, alt::Float64, vel_ii, rho_used::Float64, rho_fb::Float64)
    io = _pass_log_io()
    (io === nothing || !(alt < 3.0e5)) && return nothing
    dc = p.save_cache.drag_cache
    f = i <= length(dc) ? norm(dc[i]) : 0.0
    lock(_PASS_LOG_LOCK) do
        println(io, t, ",", Int(p.orbit_counter[i]), ",", alt, ",", norm(vel_ii), ",", rho_used, ",", rho_fb, ",", f)
    end
    return nothing
end

function get_density_callback(num_sats::Int, args::SimulationConfiguration)
    return get_density_callback(num_sats, args.dynamics_model.dynamic_effectors, args)
end

function get_density_callback(num_sats::Int, effectors::Tuple, args::SimulationConfiguration)
    # GRAM knobs are read from the run-scoped env snapshot at invocation time
    # (via _callback_env_config(p)) rather than captured from live ENV at
    # callback construction, so the callback and the RHS-side atmosphere
    # sampling always see the same run-start values.
    has_j2_effector = _uses_j2_gravity_effector(effectors)
    function update_density_sat!(i::Int, p, u, t::Float64)
        cb_env = _callback_env_config(p)
        density_model = _density_model_for_sat(p, i)
        caches = p.shared_buffers.gram_density_cache
        kin = _stage_environment_kinematics(u.sc[i], p, Float64(t))
        rho, T, wind_vec = _density_state_from_kinematics!(
            p,
            i,
            kin.pos_ii,
            kin.vel_ii,
            _extract_mass_kg(u.sc[i]),
            kin.alt,
            kin.lat,
            kin.lon,
            Float64(t),
            density_model,
            cb_env.gram_track_cache,
            cb_env.gram_runtime_stats_enabled,
            cb_env.gram_track_cache_target_use_j2 && has_j2_effector,
            caches,
        )
        _write_density_buffers!(p, i, rho, T, wind_vec, Float64(t))
        return nothing
    end

    condition(u, t, integrator) = true

    # Read the configuration from `integrator.p.args` rather than capturing
    # `args`: a captured SimulationConfiguration makes this closure's type, and
    # every callback type built from it, embed the whole configuration type,
    # which multiplies compile time.
    function affect!(integrator)
        p = integrator.p
        u = state_view(integrator)
        density_models = p.shared_buffers.density_models
        fallback_density_model = p.args.environment_model.density_model
        cb_env = _callback_env_config(p)
        use_batch = false
        batch_model = nothing
        use_gram_isolated_pool = false
        if _density_batch_enabled(cb_env, num_sats)
            batch_model = _density_batch_model_for_callback(density_models, fallback_density_model, num_sats)
            # A model without a batch method of its own would be answered by a
            # serial loop inside getDensityBatch!, which the per-spacecraft
            # region below can thread once it has measured the work.
            if !(batch_model === nothing) && !_gram_track_cache_enabled(cb_env.gram_track_cache, batch_model) &&
               !_density_queries_thread_per_spacecraft(batch_model, cb_env)
                use_batch = true
            end
        end
        if !use_batch
            gram_pool_model = _gram_isolated_pool_batch_model_for_callback(cb_env, density_models, fallback_density_model, num_sats)
            if !(gram_pool_model === nothing) && !_gram_track_cache_enabled(cb_env.gram_track_cache, gram_pool_model)
                use_batch = true
                batch_model = gram_pool_model
                use_gram_isolated_pool = true
            end
        elseif batch_model isa EnvironmentModels.GRAMAtmosphereModel
            use_gram_isolated_pool = true
        end
        # What the threaded region actually contains decides whether threading it
        # can pay, so the decision is taken after the batch route is resolved and
        # not before it. On the batch route the loop below stages altitude,
        # latitude and longitude and nothing else -- the density evaluation
        # happens afterwards, on one thread, inside getDensityBatch! -- so it is
        # light work whatever the model is. Off the batch route the loop calls
        # update_density_sat! per satellite, which is heavy exactly when the
        # model is (density_model_work_is_heavy).
        decision = _density_callback_thread_decision(
            p, p.args, num_sats;
            heavy_work=(!use_batch && _density_callback_work_is_heavy(p, num_sats))
        )
        use_threads = decision.use_threads
        started_ns = time_ns()

        if use_batch
            # Batch calls are only used when the active density path can evaluate
            # all spacecraft together without per-satellite cache state.
            if cb_env.gram_runtime_stats_enabled
                _gram_runtime_stats_update!(s -> begin
                    s.density_calls += num_sats
                    s.direct_calls += num_sats
                end)
            end
            alts = p.shared_buffers.density_batch_altitudes
            lats = p.shared_buffers.density_batch_latitudes
            lons = p.shared_buffers.density_batch_longitudes
            if use_threads
                _callback_foreach(p, :density_callback, num_sats, decision.allotment) do i
                    @inbounds begin
                        kin = _stage_environment_kinematics(u.sc[i], p, Float64(integrator.t))
                        alts[i] = kin.alt
                        lats[i] = kin.lat
                        lons[i] = kin.lon
                    end
                end
            else
                @inbounds for i in 1:num_sats
                    kin = _stage_environment_kinematics(u.sc[i], p, Float64(integrator.t))
                    alts[i] = kin.alt
                    lats[i] = kin.lat
                    lons[i] = kin.lon
                end
            end
            # The isolated GRAM pool evaluates native GRAM per satellite on its
            # own dispatch, so its width comes from a heavy-work decision rather
            # than from `decision`, which now describes the kinematics pre-fill
            # above and collapses to 1 on a light model.
            # lock_free: the pool's workers each hold their own GRAM instance
            # behind their own lock, so the shared instance's measured work
            # (whose trial times native GRAM queueing on that lock) does not
            # describe them.
            pool_allotment = use_gram_isolated_pool ?
                _density_callback_thread_decision(
                    p, p.args, num_sats; heavy_work=true, lock_free=true
                ).allotment :
                decision.allotment
            # `EnvironmentModel.wind = false` requests no winds (which also keeps
            # the isolated pool's wind-history guard out of the way) and zeroes
            # whatever wind the model still returns.
            wind_requested = EnvironmentModels._environment_wind_enabled(p)
            t_now = Float64(integrator.t)
            entry_ns = time_ns()
            trial = use_gram_isolated_pool && pool_allotment > 1 ?
                _gram_auto_route_trial(
                    p.shared_buffers.densities, p.shared_buffers.temperatures, p.shared_buffers.winds,
                    batch_model, alts, lats, lons, t_now, wind_requested, p
                ) : nothing
            tspan = _gram_integrator_tspan(integrator)
            trial === nothing || tspan === nothing || _gram_close_step!(p, entry_ns)
            route = _gram_batch_route(
                p, trial, ParallelPolicy.thread_worker_count(num_sats, max(1, pool_allotment)), t_now, tspan
            )
            # Counted by spacecraft, which neither the budget nor the route changes.
            _solve_width_note_region!(p, :gram_batch, num_sats, trial !== nothing && trial.decision === nothing)
            pooled = use_gram_isolated_pool && _gram_isolated_pool_batch_eval!(
                p.shared_buffers.densities,
                p.shared_buffers.temperatures,
                p.shared_buffers.winds,
                batch_model,
                alts,
                lats,
                lons,
                t_now,
                wind_requested,
                p;
                allotment_hint=pool_allotment,
                auto_pool=(route === :pool)
            )
            served_by_process = !pooled && _gram_process_pool_batch_eval!(
                p.shared_buffers.densities,
                p.shared_buffers.temperatures,
                p.shared_buffers.winds,
                batch_model,
                alts,
                lats,
                lons,
                t_now,
                wind_requested,
                p;
                auto_process=(route === :process),
            )
            pooled = pooled || served_by_process
            serial_started_ns = time_ns()
            if !pooled
                getDensityBatch!(
                    p.shared_buffers.densities,
                    p.shared_buffers.temperatures,
                    p.shared_buffers.winds,
                    batch_model,
                    alts,
                    lats,
                    lons,
                    t_now,
                    wind_requested,
                    p
                )
            end
            # The sample is the whole step, from this entry to the next
            # (`_gram_close_step!`), so costs outside the batch (clone
            # construction, memory pressure) count. It counts only if the batch
            # ran on the route it was timed for: a route that declined at run
            # time would otherwise be filed under the wrong route.
            if trial !== nothing && tspan !== nothing
                ran = served_by_process ? :process : pooled ? :pool : :serial
                if ran === :serial
                    p.shared_buffers.gram_serial_batch_s[] = min(
                        p.shared_buffers.gram_serial_batch_s[], (time_ns() - serial_started_ns) * 1e-9)
                end
                if ran === route
                    p.shared_buffers.gram_step_pending[] = (trial, route, entry_ns)
                else
                    p.shared_buffers.gram_step_pending[] = nothing
                    # Declined at run time: score it as a loss so the trial ends
                    # on the default instead of retrying a route that cannot run.
                    route in (:process, :pool) && ParallelPolicy.record!(trial, route, Inf)
                end
                # After the sample is stored: a started pool restarts the trial.
                _gram_process_consider!(p, trial, batch_model, wind_requested, t_now, tspan)
            end
            # The batch evaluators fill mean densities directly; give them the
            # same opt-in perturbation factor the per-spacecraft path applies.
            if p.shared_buffers.gram_density_perturbation[] !== nothing
                @inbounds for i in 1:num_sats
                    p.shared_buffers.densities[i], p.shared_buffers.temperatures[i], p.shared_buffers.winds[i] =
                        _apply_gram_density_perturbation(
                            p, i, Float64(integrator.t), alts[i],
                            p.shared_buffers.densities[i], p.shared_buffers.temperatures[i], p.shared_buffers.winds[i],
                        )
                end
            end
            EnvironmentModels._zero_environment_winds!(p, p.shared_buffers.winds)
            _write_density_time_buffers!(p, num_sats, Float64(integrator.t))
        else
            use_threads = _run_region!(
                p, :density_callback,
                _region_site(p, :density_callback),
                decision, num_sats
            ) do i
                @inbounds update_density_sat!(i, p, u, Float64(integrator.t))
            end > 1
        end
        if decision.policy_applied
            ParallelPolicy.record_policy_observation!(
                :density_callback;
                mode=decision.mode,
                num_items=num_sats,
                use_threads=use_threads,
                elapsed_ns=(time_ns() - started_ns),
                env=_policy_env_config(p),
                ctx=ParallelPolicy.policy_context_hint(p)
            )
        end
    end

    # Housekeeping, not an event: the affect refreshes the density samples in
    # p and never touches u, so the before/after saves of the DiscreteCallback
    # default would only append two more copies of every accepted step.
    return DiscreteCallback(condition, affect!; initialize=(cb, u, t, integrator) -> affect!(integrator),
        save_positions=(false, false))
end
