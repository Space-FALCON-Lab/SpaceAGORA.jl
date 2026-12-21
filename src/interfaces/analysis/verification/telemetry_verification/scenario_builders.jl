using ..SimulationModel.SimConfig: _with_fields

@inline function _period_seconds(planet, ra::Float64, rp::Float64)::Float64
    a = 0.5 * (ra + rp)
    return 2π * sqrt(a^3 / planet.μ)
end

function _planet_from_name(planet_name::String)
    key = lowercase(strip(planet_name))
    if key == "mars"
        return Mars("", SPICE_PATH)
    elseif key == "venus"
        return Venus("", SPICE_PATH)
    elseif key == "earth"
        return Earth("", SPICE_PATH)
    elseif key == "moon"
        return Moon("", SPICE_PATH)
    end
    throw(ArgumentError("Unsupported planet '$planet_name' in telemetry benchmark."))
end

function _base_gravity_effector(gravity_model::Symbol)
    if gravity_model == :inverse_squared
        return InverseSquaredGravityModel()
    elseif gravity_model == :inverse_squared_j2
        return InverseSquaredJ2GravityModel()
    end
    throw(ArgumentError("Unsupported gravity model '$gravity_model'"))
end

function _harmonics_order(degree::Int, order::Int)::Int
    if degree <= 0
        return 0
    end
    if order == 0
        return 0
    end
    if order < 0
        return degree
    end
    return min(order, degree)
end

function _nbody_primary_name(planet_name::String)::String
    key = lowercase(strip(planet_name))
    if key == "earth"
        return "Earth"
    elseif key == "mars"
        return "Mars"
    elseif key == "venus"
        return "Venus"
    elseif key == "moon"
        return "Moon"
    elseif key == "titan"
        return "Titan"
    end
    throw(ArgumentError("Unsupported N-body primary planet '$planet_name'"))
end

function _telemetry_j2_source_for_scenario(scenario_name::String)::Symbol
    default_raw = lowercase(strip(get(ENV, "SPACEAGORA_TELEMETRY_J2_SOURCE_DEFAULT", "file_c20")))
    default_source = default_raw in ("planet", "planet_j2") ? :planet_j2 : :file_c20

    scenario_set_raw = strip(get(ENV, "SPACEAGORA_TELEMETRY_J2_SOURCE_PLANET_SCENARIOS", ""))
    isempty(scenario_set_raw) && return default_source

    names = Set{String}()
    for tok in split(scenario_set_raw, ',')
        t = lowercase(strip(tok))
        isempty(t) || push!(names, t)
    end
    return lowercase(strip(scenario_name)) in names ? :planet_j2 : default_source
end

function _telemetry_coefficients_normalized_for_scenario(scenario_name::String)::Bool
    default_raw = lowercase(strip(get(ENV, "SPACEAGORA_TELEMETRY_HARMONICS_NORMALIZED_DEFAULT", "true")))
    default_normalized = !(default_raw in ("0", "false", "no", "off"))

    scenario_set_raw = strip(get(ENV, "SPACEAGORA_TELEMETRY_HARMONICS_UNNORMALIZED_SCENARIOS", ""))
    isempty(scenario_set_raw) && return default_normalized

    names = Set{String}()
    for tok in split(scenario_set_raw, ',')
        t = lowercase(strip(tok))
        isempty(t) || push!(names, t)
    end
    return lowercase(strip(scenario_name)) in names ? false : default_normalized
end

struct ScaledAerodynamicCoefficientfM <: AbstractForceTorqueModel
    model::AerodynamicCoefficientfM
    cd_scale::Float64
    function ScaledAerodynamicCoefficientfM(model::AerodynamicCoefficientfM, cd_scale::Float64)
        cd_scale > 0.0 || throw(ArgumentError("ScaledAerodynamicCoefficientfM.cd_scale must be > 0.0, got $cd_scale"))
        return new(model, cd_scale)
    end
end

@inline _dynamic_effector_threadsafe(::ScaledAerodynamicCoefficientfM)::Bool = true

# Scaling changes the full aerodynamic wrench, including lift, cross force and
# body-frame torque. Preserve the wrapped model's sampling and solver contracts.
@inline SimulationModel.environment_requirements(model::ScaledAerodynamicCoefficientfM) =
    SimulationModel.environment_requirements(model.model)

@inline SimulationModel.solver_partition(model::ScaledAerodynamicCoefficientfM) =
    SimulationModel.solver_partition(model.model)

@inline SimulationModel.DynamicEffectors.AerodynamicEffectors._thermal_incidence_mode(
    model::ScaledAerodynamicCoefficientfM,
) = SimulationModel.DynamicEffectors.AerodynamicEffectors._thermal_incidence_mode(model.model)

function SimulationModel.wrench(
    model::ScaledAerodynamicCoefficientfM,
    x::SimulationModel.StateSample,
    env::SimulationModel.EnvironmentSample,
    t::Float64,
)
    f, τ = SimulationModel.wrench(model.model, x, env, t)
    return model.cd_scale .* f, model.cd_scale .* τ
end

function SimulationModel.wrench_caching!(
    model::ScaledAerodynamicCoefficientfM,
    x::SimulationModel.StateSample,
    env::SimulationModel.EnvironmentSample,
    t::Float64,
    p::SimulationModel.ODEParams,
    sat_idx::Int,
)
    # Use the cached hook so per-link atmosphere sampling is preserved. It
    # replaces every component before scaling, including zero-density stages.
    f, τ = SimulationModel.wrench_caching!(model.model, x, env, t, p, sat_idx)
    for cache in (p.save_cache.drag_cache, p.save_cache.lift_cache, p.save_cache.cross_cache)
        cache[sat_idx] = model.cd_scale .* cache[sat_idx]
    end
    return model.cd_scale .* f, model.cd_scale .* τ
end

function _scenario_dynamic_effectors(
    cfg::AbstractScenarioConfig,
    planet,
    spacecraft;
    cd_scale::Float64=1.0,
    cr_override::Union{Nothing, Float64}=nothing
)
    effectors = Any[]

    if cfg.gravity_harmonics_degree > 0 || cfg.gravity_harmonics_gm_override_m3s2 !== nothing
        # An explicit GM override (gravity_harmonics_gm_override_m3s2) lets a
        # degree-0 (J0/point-mass) scenario pin the central-body GM to a
        # specific reference tool's own convention instead of the generic
        # per-planet `planet.μ` used by `_base_gravity_effector` below.
        # When set, the override takes priority over both the file's declared
        # `gm_m3s2` and `planet.μ`. Historical GMAT/STK comparison:
        # private `spaceagora_j0_gm_parity_investigation.md` in
        # the private research archive,
        # October 14, 2026 cleanup snapshot, original path docs/.
        harmonics_file = cfg.gravity_harmonics_file
        isempty(harmonics_file) && throw(ArgumentError(
            "Scenario $(cfg.name) sets gravity_harmonics_degree=$(cfg.gravity_harmonics_degree) but does not provide gravity_harmonics_file."
        ))
        isfile(harmonics_file) || throw(ArgumentError("Missing gravity_harmonics_file for $(cfg.name): $harmonics_file"))
        push!(
            effectors,
            GravitationalHarmonicsModel(
                cfg.gravity_harmonics_degree,
                _harmonics_order(cfg.gravity_harmonics_degree, cfg.gravity_harmonics_order),
                harmonics_file,
                planet;
                coefficients_normalized=_telemetry_coefficients_normalized_for_scenario(cfg.name),
                j2_source=_telemetry_j2_source_for_scenario(cfg.name),
                gm_m3s2=cfg.gravity_harmonics_gm_override_m3s2
            )
        )
    else
        push!(effectors, _base_gravity_effector(cfg.gravity_model))
    end

    if !isempty(cfg.nbody_bodies)
        push!(
            effectors,
            NBodyGravityModel(
                body_names=Tuple(cfg.nbody_bodies),
                primary_body_name=_nbody_primary_name(cfg.planet_name),
                planet=planet
            )
        )
    end

    if cfg.srp_enabled
        area_m2 = cfg.srp_area_m2 > 0.0 ? cfg.srp_area_m2 : Float64(spacecraft.root.ref_area)
        area_m2 > 0.0 || throw(ArgumentError("Scenario $(cfg.name) SRP area must be > 0.0 m^2"))
        cr_value = cr_override === nothing ? cfg.srp_cr : Float64(cr_override)
        push!(effectors, SolarRadiationPressureModel(cr_value, area_m2))
    end

    if cfg.drag_enabled
        aero = AerodynamicCoefficientfM(
            fixed_attitude_incidence=cfg.aero_fixed_attitude_incidence)
        if isapprox(cd_scale, 1.0; rtol=0.0, atol=1e-12)
            push!(effectors, aero)
        else
            push!(effectors, ScaledAerodynamicCoefficientfM(aero, cd_scale))
        end
    end
    return Tuple(effectors)
end

function _scenario_density_model(cfg::AbstractScenarioConfig)
    cfg.drag_enabled || return SimulationModel.NoAtmosphereModel()
    if cfg.atmosphere_truth.atmosphere_model == "tabulated_flight"
        return _make_tabulated_flight_density_model(cfg.initial_time, cfg.atmosphere_truth;
            epoch_orbit_offset=hasproperty(cfg, :epoch_orbit_offset) ? cfg.epoch_orbit_offset : nothing)
    end
    if cfg.atmosphere_truth.atmosphere_model == "gram_pass_exponential"
        return _make_pass_exponential_density_model(cfg.planet_name, cfg.initial_time, cfg.atmosphere_truth, cfg.EI_km)
    end
    if cfg.atmosphere_truth.atmosphere_model == "tabulated_time"
        return _make_time_tabulated_density_model(cfg.atmosphere_truth)
    end
    if cfg.atmosphere_truth.atmosphere_model == "nrlmsise00"
        lowercase(strip(cfg.planet_name)) == "earth" || throw(ArgumentError(
            "atmosphere_truth.atmosphere_model=\"nrlmsise00\" is Earth-only " *
            "(scenario planet '$(cfg.planet_name)')."
        ))
        return SimulationModel.NRLMSISE00AtmosphereModel(use_space_indices=true)
    end
    return _make_required_gram_density_model(cfg.planet_name, cfg.initial_time, cfg.atmosphere_truth)
end

# Flight-measured density table (see build script in the lab notes): one row
# per (pass, leg, 1 km altitude bin) with mean density, its standard error,
# and the pass periapsis UTC. Loaded into per-pass in/out profiles keyed by
# elapsed time from the scenario epoch; nearest pass answers each query, so
# archive gaps fall back to the neighboring pass (counted and logged here).
function _make_tabulated_flight_density_model(
    initial_time::InitialTime,
    truth::AtmosphereTruthConfig;
    epoch_orbit_offset::Union{Nothing, Float64}=nothing
)
    path = truth.tabulated_flight_file
    isfile(path) || throw(ArgumentError("tabulated_flight_file not found: $path"))
    tbl = DataFrame(Arrow.Table(path))
    for col in ("P", "leg", "alt_km", "rho_kgm3", "sigma_kgm3", "t_peri_utc")
        hasproperty(tbl, Symbol(col)) || throw(ArgumentError("tabulated_flight_file missing column '$col'"))
    end
    epoch = DateTime(
        Int(initial_time.year), Int(initial_time.month), Int(initial_time.day),
        Int(initial_time.hour), Int(initial_time.minute)
    ) + Millisecond(round(Int, 1000 * Float64(initial_time.second)))
    pass_ids = sort(unique(Int.(tbl.P)))
    peri_el = Float64[]
    alt_pairs = NTuple{2, Vector{Float64}}[]
    log_pairs = NTuple{2, Vector{Float64}}[]
    sig_pairs = NTuple{2, Vector{Float64}}[]
    for pid in pass_ids
        sub = tbl[Int.(tbl.P) .== pid, :]
        t_peri = DateTime(first(sub.t_peri_utc)[1:19])
        push!(peri_el, Float64(Dates.value(t_peri - epoch)) / 1000.0)
        alts = (Float64[], Float64[]); logs = (Float64[], Float64[]); sigs = (Float64[], Float64[])
        for r in eachrow(sub)
            li = r.leg == "in" ? 1 : 2
            rho = Float64(r.rho_kgm3)
            rho > 0.0 || continue
            push!(alts[li], Float64(r.alt_km) * 1000.0)
            push!(logs[li], log(rho))
            push!(sigs[li], Float64(r.sigma_kgm3) / rho)   # sigma of log-density
        end
        for li in (1, 2)
            ord = sortperm(alts[li])
            permute!(alts[li], ord); permute!(logs[li], ord); permute!(sigs[li], ord)
        end
        push!(alt_pairs, alts); push!(log_pairs, logs); push!(sig_pairs, sigs)
    end
    ord = sortperm(peri_el)
    n_gaps = isempty(pass_ids) ? 0 : (maximum(pass_ids) - minimum(pass_ids) + 1 - length(pass_ids))
    # Pass keying registers the simulated orbit counter to the flight pass
    # numbering: the epoch lies just after flight periapsis P = epoch_orbit_offset
    # and orbit_counter starts at 1, incrementing at each simulated apoapsis, so
    # the simulated pass with counter c is flight pass c + epoch_orbit_offset - 1
    # (the registration the scorer and the maneuver replay use).
    rule = truth.tabulated_flight_pass_rule
    keyed = rule != "time"
    keyed && epoch_orbit_offset === nothing && throw(ArgumentError(
        "atmosphere_truth.tabulated_flight_pass_rule=\"$rule\" requires the scenario's epoch_orbit_offset"))
    offset = keyed ? round(Int, epoch_orbit_offset) - 1 : 0
    keyed && !issorted(pass_ids[ord]) && throw(ArgumentError(
        "tabulated_flight_file pass numbers must increase with periapsis time for pass_rule=\"$rule\": $path"))
    println("tabulated_flight: $(length(pass_ids)) passes, $(nrow(tbl)) bins, " *
            "$(n_gaps) archive gaps (nearest-pass fallback), sigma_scale=$(truth.tabulated_flight_sigma), " *
            "pass_rule=$rule" * (keyed ? " counter_pass_offset=$(offset)" : ""))
    return SimulationModel.TabulatedFlightAtmosphereModel(
        peri_el[ord], alt_pairs[ord], log_pairs[ord], sig_pairs[ord],
        truth.tabulated_flight_sigma, 3.4, 188.92,
        keyed ? pass_ids[ord] : Int[], offset,
        rule == "flown_clock_leg" ? :flown_clock : :radial_velocity
    )
end

# GRAM fallback plus the per-pass exponential profiles of pass_exponential_file
# (CSV columns pass, h_peri_km, scale_height_km, pdyn_Nm2, dv_mps; an empty
# pdyn_Nm2 or dv_mps cell means that quantity is not given for the pass, and
# exactly one of the two must be). The profile applies below the scenario EI.
function _make_pass_exponential_density_model(
    planet_name::String,
    initial_time::InitialTime,
    truth::AtmosphereTruthConfig,
    EI_km::Float64
)
    path = truth.pass_exponential_file
    isfile(path) || throw(ArgumentError("pass_exponential_file not found: $path"))
    tbl = DataFrame(CSV.File(path))
    for col in ("pass", "h_peri_km", "scale_height_km", "pdyn_Nm2", "dv_mps")
        hasproperty(tbl, Symbol(col)) || throw(ArgumentError("pass_exponential_file missing column '$col'"))
    end
    nanmiss(x) = ismissing(x) ? NaN : Float64(x)
    ord = sortperm(Int.(tbl.pass))
    fallback = _make_required_gram_density_model(planet_name, initial_time, truth)
    model = SimulationModel.PassKeyedExponentialAtmosphereModel(
        fallback,
        Int.(tbl.pass)[ord],
        nanmiss.(tbl.pdyn_Nm2)[ord],
        nanmiss.(tbl.dv_mps)[ord],
        Float64.(tbl.h_peri_km)[ord] .* 1000.0,
        Float64.(tbl.scale_height_km)[ord] .* 1000.0;
        counter_pass_offset=truth.pass_exponential_counter_offset,
        entry_interface_m=EI_km * 1000.0,
        rho_scale=truth.pass_exponential_scale
    )
    println("pass_exponential: $(length(model.pass_id)) passes ($(isempty(model.pass_id) ? "none" : "$(first(model.pass_id))..$(last(model.pass_id))")), " *
            "$(count(!isnan, model.pdyn_Nm2)) by pdyn and $(count(!isnan, model.dv_mps)) by dv, " *
            "counter_pass_offset=$(model.counter_pass_offset), rho_scale=$(model.rho_scale), EI=$(EI_km) km, fallback=$(nameof(typeof(fallback)))")
    return model
end

# Loads a rho(t) table (CSV or Arrow; columns time_s, rho_kgm3) for the
# "tabulated_time" scenario density source. Times are scenario elapsed seconds,
# so the table's epoch must equal the scenario initial_time — document the
# epoch alongside the table.
function _make_time_tabulated_density_model(truth::AtmosphereTruthConfig)
    path = truth.tabulated_time_file
    isfile(path) || throw(ArgumentError("tabulated_time_file not found: $path"))
    tbl = endswith(lowercase(path), ".csv") ?
        DataFrame(CSV.File(path)) : DataFrame(Arrow.Table(path))
    for col in ("time_s", "rho_kgm3")
        hasproperty(tbl, Symbol(col)) || throw(ArgumentError(
            "tabulated_time_file missing column '$col' (needs time_s, rho_kgm3)"
        ))
    end
    ord = sortperm(Float64.(tbl.time_s))
    println("tabulated_time: $(nrow(tbl)) nodes spanning " *
            "$(round((maximum(tbl.time_s) - minimum(tbl.time_s)) / 3600.0, digits=2)) h, " *
            "scale=$(truth.tabulated_time_scale)")
    return SimulationModel.TimeTabulatedAtmosphereModel(
        Float64.(tbl.time_s)[ord],
        Float64.(tbl.rho_kgm3)[ord];
        scale=truth.tabulated_time_scale,
        temperature_k=truth.tabulated_time_temperature_k
    )
end

Base.@kwdef struct _GRAMOfflineSurrogateFallbackBase
    planet_name::String
end

function SimulationModel.EnvironmentModels._gram_point_density(
    model::_GRAMOfflineSurrogateFallbackBase,
    h::Float64,
    lat::Float64,
    lon::Float64,
    el_time::Float64,
    wind::Bool
)::Tuple{Float64, Float64, SVector{3, Float64}}
    # Library-less fallback cannot query native GRAM point model; return vacuum-like fallback.
    return 0.0, 200.0, SVector{3, Float64}(0.0, 0.0, 0.0)
end

@inline function _is_gram_library_missing_error(err)::Bool
    msg = lowercase(sprint(showerror, err))
    return occursin("gram shared library", msg) || occursin("gram_lib", msg)
end

function _libraryless_gram_surrogate_enabled()::Bool
    return _safe_parse_bool(get(ENV, "SPACEAGORA_TELEMETRY_ALLOW_GRAM_OFFLINE_NO_LIB", "1"), true)
end

function _try_libraryless_gram_surrogate(planet_name::String, truth::AtmosphereTruthConfig)
    # gram_offline_surrogate="off" opts the scenario out of every surrogate
    # path, including this library-missing fallback: a benchmark pinned to the
    # native model must fail rather than silently fly the frozen-epoch grid.
    truth.gram_offline_surrogate == "off" && return nothing
    _libraryless_gram_surrogate_enabled() || return nothing
    planet_key = lowercase(strip(planet_name))
    surrogate_file = try
        Base.invokelatest(SimulationModel.EnvironmentModels._gram_default_surrogate_file, planet_key)
    catch
        ""
    end
    isempty(surrogate_file) && return nothing
    isfile(surrogate_file) || return nothing
    base_model = _GRAMOfflineSurrogateFallbackBase(planet_name=planet_key)
    return GRAMAtmosphereModelSurrogate(base_model, surrogate_file, nothing)
end

function _make_required_gram_density_model(
    planet_name::String,
    initial_time::InitialTime,
    truth::AtmosphereTruthConfig
)
    try
        return Base.invokelatest(
            GRAMAtmosphereModel;
            planet_name=planet_name,
            initial_time=initial_time,
            seed=truth.gram_seed,
            gram_min_relative_step_size=truth.gram_min_relative_step_size,
            gram_perturbation_scales=truth.gram_perturbation_scales,
            mars_map_year=truth.mars_map_year,
            mars_mgcm_dust_levels=truth.mars_mgcm_dust_levels,
            mars_dust_storm=truth.mars_dust_storm,
            mars_f107=truth.mars_f107,
            mars_wind_scales=truth.mars_wind_scales,
            mars_mola_heights=truth.mars_mola_heights,
            mars_min_max=truth.mars_min_max
        )
    catch err
        msg = sprint(showerror, err)
        if _is_gram_library_missing_error(err)
            offline_model = _try_libraryless_gram_surrogate(planet_name, truth)
            if offline_model !== nothing
                @warn "GRAM shared library unavailable; using library-less GRAM offline surrogate fallback for telemetry." planet=planet_name surrogate_file=offline_model.surrogate_file
                return offline_model
            end
        end
        throw(ErrorException("GRAM atmosphere initialization failed for planet=$planet_name initial_time=$(initial_time): $msg"))
    end
end

function _make_spacecraft(cfg::SpacecraftConfig, ic::AbstractInitialCondition)
    return make_three_body_spacecraft(
        bus_dims=cfg.bus_dims,
        panel_dims=cfg.panel_dims,
        bus_mass=cfg.bus_mass_kg,
        panel_mass_each=cfg.panel_mass_each_kg,
        panel_offset_y=cfg.panel_offset_y_m,
        ic=ic,
        prop_mass=cfg.prop_mass_kg,
        id=cfg.id,
        bus_ram_face=cfg.bus_ram_face,
        bus_attitude_q=cfg.bus_attitude_q,
        panel_attitude_q_left=cfg.panel_attitude_q_left,
        panel_attitude_q_right=cfg.panel_attitude_q_right
    )
end

function _with_stop_on_entry(args::SimulationConfiguration, stop_on_entry::Bool)::SimulationConfiguration
    return _with_configuration(args;
        mission_configuration=_with_fields(args.mission_configuration; stop_on_entry=stop_on_entry))
end

function _with_environment_wind(args::SimulationConfiguration, include_wind::Bool)::SimulationConfiguration
    return _with_configuration(args;
        environment_model=_with_fields(args.environment_model; wind=include_wind),
    )
end

@inline function _has_campaign_maneuvers(cfg::OrbitEventsScenarioConfig)::Bool
    return !isempty(cfg.maneuver_orbit_numbers)
end

function _with_campaign_maneuvers(args::SimulationConfiguration, cfg::OrbitEventsScenarioConfig)::SimulationConfiguration
    !_has_campaign_maneuvers(cfg) && return args

    n_sats = length(args.dynamics_model.spacecraft)
    n_sats == 1 || throw(ArgumentError(
        "Telemetry campaign maneuvers currently support exactly one spacecraft; got $n_sats for scenario $(cfg.name)."
    ))
    cfg.maneuver_thrust_n > 0.0 || throw(ArgumentError("maneuvers.thrust_n must be > 0.0 for scenario $(cfg.name)"))
    cfg.maneuver_isp_s > 0.0 || throw(ArgumentError("maneuvers.isp_s must be > 0.0 for scenario $(cfg.name)"))
    cfg.maneuver_guidance_rate_s > 0.0 || throw(ArgumentError("maneuvers.guidance_rate_s must be > 0.0 for scenario $(cfg.name)"))
    cfg.maneuver_control_rate_s > 0.0 || throw(ArgumentError("maneuvers.control_rate_s must be > 0.0 for scenario $(cfg.name)"))

    thruster = BaseThrusterModel(
        thrust=fill(cfg.maneuver_thrust_n, n_sats),
        direction=fill(0.0, n_sats),
        Δv=fill(0.0, n_sats),
        start_burn_time=fill(-1.0, n_sats),
        stop_burn_time=fill(-1.0, n_sats),
        Isp=fill(cfg.maneuver_isp_s, n_sats)
    )
    # Diagnostic replay scaling: convert flight apoapsis altitudes to radii
    # with the equatorial radius; the flight/sim RATIO is insensitive to the
    # (identical) altitude-to-radius convention at the <0.2% level.
    flight_apo_radius_m = if cfg.maneuver_replay_scale_mode == "flight_apoapsis_ratio"
        planet = args.environment_model.planet
        println("maneuver_replay_scale context=$(cfg.name) mode=flight_apoapsis_ratio burns=$(length(cfg.maneuver_flight_apoapsis_alt_m))")
        Float64[alt + planet.Rp_e for alt in cfg.maneuver_flight_apoapsis_alt_m]
    else
        Float64[]
    end
    guidance_effector = AerobrakingCampaignPropulsiveManeuverGuidanceModel(
        maneuver_orbit_number=cfg.maneuver_orbit_numbers,
        maneuver_Δv=cfg.maneuver_delta_v_mps,
        maneuver_flight_apoapsis_radius_m=flight_apo_radius_m
    )
    return _with_configuration(args;
        guidance_model=GuidanceModel(
            guidance_effectors=(guidance_effector,),
            guidance_rates=[cfg.maneuver_guidance_rate_s]
        ),
        control_model=ControlModel(
            control_effectors=(thruster,),
            control_rates=[cfg.maneuver_control_rate_s]
        ),
    )
end

function _with_orbit_mission(
    args::SimulationConfiguration,
    target_orbits::Int,
    mission_time_s::Float64
)::SimulationConfiguration
    mission_cfg = _with_fields(args.mission_configuration;
        mission_type=MissionOrbits,
        number_of_orbits=target_orbits,
        mission_time=mission_time_s,
    )
    return _with_configuration(args;
        mission_configuration=mission_cfg,
    )
end

# Body-mean-equator inertial axes expressed in J2000: z along the body pole,
# x along the ascending node of the body equator on the J2000 equator.
function _body_equator_frame_rotation(pole_j2000::SVector{3, Float64})::SMatrix{3, 3, Float64, 9}
    ẑ = pole_j2000 / norm(pole_j2000)
    node = SVector{3, Float64}(-ẑ[2], ẑ[1], 0.0)
    node_mag = norm(node)
    node_mag <= 1e-12 && return SMatrix{3, 3, Float64}(1.0I)
    x̂ = node / node_mag
    ŷ = cross(ẑ, x̂)
    return hcat(x̂, ŷ, ẑ)
end

# Flight-dynamics products for Venus/Mars scenarios publish osculating elements
# referenced to the body mean equator, while the engine propagates in J2000
# (dynamics_rhs build_initial_conditions). Elements flagged body_equator_inertial
# are therefore converted to a J2000 Cartesian state here, using the same pole
# model (ephemerides_frame_lpi) the propagation itself uses.
function _initial_condition_in_j2000(
    ic::InitialCondition,
    planet,
    initial_time,
    element_frame::Symbol
)::SimulationModel.AbstractInitialCondition
    element_frame === :j2000 && return ic
    element_frame === :body_equator_inertial || throw(ArgumentError(
        "Unsupported element_frame=$element_frame for orbit-element initial conditions."
    ))
    model = SimulationModel.SpiceEphemeridesModel()
    et = SimulationModel.EphemeridesModels.ephemerides_epoch_seconds(model, initial_time)
    l_pi = SimulationModel.EphemeridesModels.ephemerides_frame_lpi(model, planet, et)
    pole_j2000 = SVector{3, Float64}(l_pi[3, 1], l_pi[3, 2], l_pi[3, 3])
    rot = _body_equator_frame_rotation(pole_j2000)
    r_body, v_body = SimulationEngine.orbitalelemtorv(ic, planet)
    return CartesianInitialCondition(
        rot * SVector{3, Float64}(r_body),
        rot * SVector{3, Float64}(v_body)
    )
end

# Initial condition for an orbit-events scenario. The exact NAV-kernel Cartesian
# state (initial_state_j2000_m) takes precedence when the manifest provides it;
# the published osculating elements are then documentation only. Otherwise the
# elements are used, converted to J2000 axes if flagged body_equator_inertial.
function _scenario_initial_condition(
    cfg::OrbitEventsScenarioConfig,
    planet
)::SimulationModel.AbstractInitialCondition
    state = cfg.initial_state_j2000_m
    if state !== nothing
        println("initial_state_j2000: kernel Cartesian override active context=$(cfg.name)")
        return CartesianInitialCondition(
            SVector{3, Float64}(state[1], state[2], state[3]),
            SVector{3, Float64}(state[4], state[5], state[6])
        )
    end
    rp_m = planet.Rp_e + cfg.rp_altitude_m
    ic_elements = InitialCondition(
        ra=cfg.ra_m,
        rp=rp_m,
        i=cfg.i_deg,
        ω=cfg.aop_deg,
        Ω=cfg.raan_deg,
        ν=cfg.ta_deg
    )
    return _initial_condition_in_j2000(ic_elements, planet, cfg.initial_time, cfg.element_frame)
end

function _make_orbit_args(
    cfg::OrbitEventsScenarioConfig,
    target_orbits::Int;
    cd_scale::Float64=1.0,
    cr_override::Union{Nothing, Float64}=nothing
)::SimulationConfiguration
    planet = _planet_from_name(cfg.planet_name)
    rp_m = planet.Rp_e + cfg.rp_altitude_m
    ic = _scenario_initial_condition(cfg, planet)

    spacecraft = _make_spacecraft(cfg.spacecraft, ic)
    dynamic_effectors = _scenario_dynamic_effectors(
        cfg,
        planet,
        spacecraft;
        cd_scale=cd_scale,
        cr_override=cr_override
    )
    density_model = _scenario_density_model(cfg)

    period_s = _period_seconds(planet, cfg.ra_m, rp_m)
    mission_time_s = target_orbits * period_s

    base = make_example_config(
        planet=planet,
        spacecraft=spacecraft,
        mission_time=mission_time_s,
        initial_time=cfg.initial_time,
        dynamic_effectors=dynamic_effectors,
        density_model=density_model,
        orientation_sim=false,
        keplerian=false,
        EI_km=cfg.EI_km,
        verbose=false
    )
    with_orbits = _with_orbit_mission(base, target_orbits, mission_time_s)
    with_wind = _with_environment_wind(with_orbits, cfg.include_wind)
    return _with_campaign_maneuvers(_with_stop_on_entry(with_wind, cfg.stop_on_entry), cfg)
end

function _make_time_aligned_args(
    cfg::TimeAlignedScenarioConfig,
    mission_time_s::Float64,
    ic::AbstractInitialCondition;
    cd_scale::Float64=1.0,
    cr_override::Union{Nothing, Float64}=nothing
)::SimulationConfiguration
    planet = _planet_from_name(cfg.planet_name)
    # Historical note: drag_enabled scenarios starting above EI_km used to lose
    # aero silently on the split/implicit solver paths, which zeroed forces
    # above the entry interface for every density model. The implicit partition
    # now keeps aero engaged at all altitudes for density models that do not
    # vanish above EI, so no manifest-side EI_km workaround is needed.
    spacecraft = _make_spacecraft(cfg.spacecraft, ic)
    dynamic_effectors = _scenario_dynamic_effectors(
        cfg,
        planet,
        spacecraft;
        cd_scale=cd_scale,
        cr_override=cr_override
    )
    density_model = _scenario_density_model(cfg)

    base = make_example_config(
        planet=planet,
        spacecraft=spacecraft,
        mission_time=mission_time_s,
        initial_time=cfg.initial_time,
        dynamic_effectors=dynamic_effectors,
        density_model=density_model,
        orientation_sim=false,
        keplerian=false,
        EI_km=cfg.EI_km,
        verbose=false
    )
    return _with_stop_on_entry(_with_environment_wind(base, cfg.include_wind), cfg.stop_on_entry)
end

function _has_high_fidelity_effectors(args::SimulationConfiguration)::Bool
    return any(
        eff -> (
            eff isa GravitationalHarmonicsModel ||
            eff isa NBodyGravityModel ||
            eff isa SolarRadiationPressureModel
        ),
        args.dynamics_model.dynamic_effectors
    )
end

function _with_study_settings(args::SimulationConfiguration; quick::Bool=false)::SimulationConfiguration
    hf = _has_high_fidelity_effectors(args)
    rel_orbit_base = min(quick ? 5e-7 : 1e-7, STRICT_REL_ORBIT)
    abs_orbit_base = min(quick ? 5e-9 : 1e-9, STRICT_ABS_ORBIT)
    rel_atm_base = min(quick ? 1e-6 : 1e-7, STRICT_REL_ATM)
    abs_atm_base = min(quick ? 1e-8 : 1e-9, STRICT_ABS_ATM)
    # SPACEAGORA_TELEMETRY_{RELTOL,ABSTOL}_{ORBIT,ATM} may TIGHTEN the study
    # tolerances but never loosen them past the study bases (these variables
    # were historically accepted by callers and silently ignored here).
    rel_orbit_env = _parse_positive_float_env("SPACEAGORA_TELEMETRY_RELTOL_ORBIT")
    abs_orbit_env = _parse_positive_float_env("SPACEAGORA_TELEMETRY_ABSTOL_ORBIT")
    rel_atm_env = _parse_positive_float_env("SPACEAGORA_TELEMETRY_RELTOL_ATM")
    abs_atm_env = _parse_positive_float_env("SPACEAGORA_TELEMETRY_ABSTOL_ATM")
    rel_orbit = rel_orbit_env === nothing ? rel_orbit_base : min(rel_orbit_env, rel_orbit_base)
    abs_orbit = abs_orbit_env === nothing ? abs_orbit_base : min(abs_orbit_env, abs_orbit_base)
    rel_atm = rel_atm_env === nothing ? rel_atm_base : min(rel_atm_env, rel_atm_base)
    abs_atm = abs_atm_env === nothing ? abs_atm_base : min(abs_atm_env, abs_atm_base)
    # SPACEAGORA_TELEMETRY_TOLERANCE_SCALE multiplies all four, after the
    # overrides above, so a sweep can loosen or tighten the study tolerances
    # together (the overrides alone can only tighten). 1.0 is bit-identical.
    tol_scale = something(_parse_positive_float_env("SPACEAGORA_TELEMETRY_TOLERANCE_SCALE"), 1.0)
    rel_orbit *= tol_scale
    abs_orbit *= tol_scale
    rel_atm *= tol_scale
    abs_atm *= tol_scale
    dt_orbit_base = min(quick ? (hf ? 180.0 : 240.0) : (hf ? 60.0 : 120.0), STRICT_DT_ORBIT)
    dt_atm_base = min(quick ? (hf ? 2.0 : 5.0) : (hf ? 0.2 : 0.5), STRICT_DT_ATM)
    dt_orbit_env = _parse_positive_float_env("SPACEAGORA_TELEMETRY_DT_MAX_ORBIT")
    dt_atm_env = _parse_positive_float_env("SPACEAGORA_TELEMETRY_DT_MAX_ATM")
    dt_orbit = dt_orbit_env === nothing ? dt_orbit_base : min(dt_orbit_env, STRICT_DT_ORBIT)
    dt_atm = dt_atm_env === nothing ? dt_atm_base : min(dt_atm_env, STRICT_DT_ATM)
    # SPACEAGORA_TELEMETRY_DT_MAX_SCALE multiplies both step caps, after the
    # overrides above, so a tolerance sweep can lift the caps until the
    # tolerance alone sets the step. 1.0 is bit-identical.
    dt_scale = something(_parse_positive_float_env("SPACEAGORA_TELEMETRY_DT_MAX_SCALE"), 1.0)
    dt_orbit *= dt_scale
    dt_atm *= dt_scale
    return _with_configuration(args;
        simulation_settings=SimulationSettings(
            results=true,
            verbose=false,
            results_directory=args.simulation_settings.results_directory,
            generate_plots=false,
            generate_filenames=false,
            normalize=false,
            save_csv=true
        ),
        mission_configuration=_with_fields(args.mission_configuration; num_steps_to_save=2000),
        integration_tolerances=IntegrationTolerances(
            reltol_orbit=rel_orbit,
            abstol_orbit=abs_orbit,
            dt_max_orbit=dt_orbit,
            reltol_atmosphere=rel_atm,
            abstol_atmosphere=abs_atm,
            dt_max_atmosphere=dt_atm
        ),
    )
end

function _save_fields_for_study()
    pos_getter = (u, t, integrator) -> begin
        out = Vector{SVector{3, Float64}}(undef, length(u.sc))
        @inbounds for i in eachindex(u.sc)
            out[i] = SVector{3, Float64}(u.sc[i].pos)
        end
        return out
    end
    vel_getter = (u, t, integrator) -> begin
        out = Vector{SVector{3, Float64}}(undef, length(u.sc))
        @inbounds for i in eachindex(u.sc)
            out[i] = SVector{3, Float64}(u.sc[i].vel)
        end
        return out
    end

    return [
        SaveField(:position, pos_getter; per_satellite=true, column_prefix="pos"),
        SaveField(:velocity, vel_getter; per_satellite=true, column_prefix="vel")
    ]
end
