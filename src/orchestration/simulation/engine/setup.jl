using ..SimulationModel.FrameTransforms
using LinearAlgebra
using StaticArrays
using LoopVectorization
using ComponentArrays
using OrdinaryDiffEq
using OrdinaryDiffEqHighOrderRK: DP8
using OrdinaryDiffEqMultirate: MRIGARKERK45a
using OrdinaryDiffEqSDIRK: KenCarp4, KenCarp47, KenCarp58, NLNewton
using OrdinaryDiffEqSymplecticRK: KahanLi8
import SciMLBase
import LinearSolve
using DiffEqCallbacks
using CSV
using DataFrames
using Polyester
# Named only to require 0.5.8: Polyester's idle workers spin here for up to 2^20 pauses, and
# before that release a garbage collection had to wait for them (2.7 s of a 43.7 s solve).
import ThreadingUtilities
using Arrow
using Dates
using Serialization
using SHA
using TOML

const _normalize_warning_emitted = Ref(false)
const RESULTS_BUNDLE_SCHEMA_VERSION = "1"
# The long layout's bundle (`results_layout=:long`): its own files and `layout` key.
const LONG_RESULTS_BUNDLE_SCHEMA_VERSION = "2"
const CHECKPOINT_SCHEMA_VERSION = "1"
const NBODY_EPHEMERIS_CACHE_SCHEMA_VERSION = "1"
const _EPHEMERIS_REUSE_LOCK = ReentrantLock()
const SRPEphemerisReuseKey = Tuple{String, Int64, Int64, Int64}
const NBodyEphemerisReuseKey = Tuple{String, String, Int64, Int64, Int64}
const PlanetFrameEphemerisReuseKey = Tuple{String, String, NTuple{9, Int64}, Int64, Int64, Int64}
const _SRP_EPHEMERIS_REUSE_CACHE = Dict{SRPEphemerisReuseKey, SimulationModel.SRPSunEphemerisCache}()
const _NBODY_EPHEMERIS_REUSE_CACHE = Dict{NBodyEphemerisReuseKey, SimulationModel.NBodyEphemerisCache}()
const _PLANET_FRAME_EPHEMERIS_REUSE_CACHE = Dict{PlanetFrameEphemerisReuseKey, SimulationModel.PlanetFrameEphemerisCache}()
const _NBODY_EPHEMERIS_PREWARMED_CACHE = Dict{NBodyEphemerisReuseKey, SimulationModel.NBodyEphemerisCache}()

@inline _typed_normalize_warning_enabled() = _engine_env_get("SPACEAGORA_WARN_NORMALIZE", "1") == "1"
@inline _typed_allow_transition_normalize() = _engine_env_get("SPACEAGORA_ALLOW_TYPED_NORMALIZE", "0") == "1"
@inline _typed_save_bundle_enabled() = _engine_env_get("SPACEAGORA_SAVE_BUNDLE", "1") == "1"
@inline _typed_checkpoint_enabled(args) = args.simulation_settings.checkpoint_enabled || args.simulation_settings.resume_from_checkpoint

Base.@nospecializeinfer function _validate_orientation_inertia!(args)
    @nospecialize
    if !args.mission_configuration.orientation_sim
        return nothing
    end
    for (i, sc) in enumerate(args.dynamics_model.spacecraft)
        # Articulated spacecraft use the link inertias; `inertia_tensor` is ignored.
        SimulationModel.articulated_has_moving_joints(sc) && continue
        inertia_tensor = sc.inertia_tensor
        inertia_matrix = Matrix(inertia_tensor)
        if !all(isfinite, inertia_matrix)
            throw(ArgumentError("Spacecraft index $i has non-finite inertia tensor entries, required for orientation_sim=true."))
        end
        if !issymmetric(inertia_matrix)
            throw(ArgumentError("Spacecraft index $i has non-symmetric inertia tensor, required for orientation_sim=true."))
        end
        if !isposdef(Symmetric(inertia_matrix))
            throw(ArgumentError("Spacecraft index $i has non-positive-definite inertia tensor, required for orientation_sim=true."))
        end
    end
    return nothing
end

# A spacecraft's id names it in the scene and viewer, seeds its sensors' noise
# and names its ensemble folder, so spacecraft that share an id are confused
# there. Repeated ids warn once per process; SpaceAGORA 1.0 will refuse them.
Base.@nospecializeinfer function _warn_repeated_spacecraft_ids(args)
    @nospecialize
    ids = [sc.id for sc in args.dynamics_model.spacecraft]
    allunique(ids) && return nothing
    repeated = sort!(unique(id for id in ids if count(==(id), ids) > 1))
    shown = map(first(repeated, 3)) do id
        positions = findall(==(id), ids)
        "id $id at positions $(join(first(positions, 4), ", "))$(length(positions) > 4 ? ", ..." : "")"
    end
    listing = join(shown, "; ") * (length(repeated) > 3 ? "; and $(length(repeated) - 3) more ids" : "")
    SimulationModel.HookDeprecation._hook_deprecation((:SpacecraftModel, :repeated_id),
        "Spacecraft ids repeat ($listing). An id names its spacecraft in the scene and viewer, seeds its " *
        "sensors' noise and names its ensemble folder. Repeated ids are deprecated and SpaceAGORA 1.0 will " *
        "refuse them: give each spacecraft its own id (build_constellation and walker_constellation number them).")
    return nothing
end

Base.@nospecializeinfer function _validate_thermal_model_support!(args)
    @nospecialize
    thermal_model = args.environment_model.thermal_model
    if !hasmethod(SimulationModel.getHeatRate, Tuple{typeof(thermal_model), Float64, Float64, Float64, Float64, Float64})
        throw(ArgumentError(
            "Thermal model $(nameof(typeof(thermal_model))) must implement " *
            "getHeatRate(model, S, T, ρ, v, α)::Float64."
        ))
    end
    return nothing
end

# Where a model of this kind is configured, from the abstract type it subtypes.
function _model_kind_container(model)::Union{Nothing, String}
    AT = SimulationModel.AbstractTypes
    model isa AT.AbstractGuidanceModel && return "guidance_model"
    model isa AT.AbstractNavigationModel && return "navigation_model"
    (model isa AT.AbstractControlEffectorModel || model isa AT.AbstractThrusterModel) && return "control_model"
    model isa AT.AbstractForceTorqueModel && return "dynamics_model.dynamic_effectors"
    return nothing
end

# Whether `f` has some method for `T` in its first argument, whatever the others.
# An untyped fallback accepts every type, so it does not count.
_has_methods_for(f, ::Type{T}) where {T} = any(methods(f)) do m
    m.sig === Tuple{typeof(f), ntuple(_ -> Any, m.nargs - 1)...} && return false
    return typeintersect(m.sig, Tuple{typeof(f), T, Vararg{Any}}) !== Union{}
end

function _missing_hook_line(location::String, container::String, model, f, needed::String)::String
    T = typeof(model)
    line = "$location ($(nameof(T))) has no method $needed."
    _has_methods_for(f, T) &&
        (line *= " It has methods of that function, but none accepts the arguments this run passes.")
    kind = _model_kind_container(model)
    if kind !== nothing && kind != container
        line *= " Its type belongs in $kind."
    end
    return line
end

# The argument types the engine passes to the hooks in this run: the full state at
# the GNC ticks and the run's parameters. The time is a Float64 and the spacecraft
# index an Int.
_hook_call_types(u0, p) = (state=typeof(u0), params=typeof(p))

# The hooks the engine calls on each guidance, navigation and control effector,
# force/torque model and density model, checked before integration so that a
# missing method stops the run with the model's name instead of a MethodError in
# the middle of the solve. `hasmethod` on the run's concrete argument types is
# the same lookup the calls make, so a method typed more narrowly than what the
# engine passes (`u::Vector{Float64}` for a ComponentVector state) is refused
# and one typed more broadly (`u`, `u::AbstractVector`, `u::ComponentVector`) is
# accepted; on abstract argument types it would refuse the latter. The thermal
# model is checked by `_validate_thermal_model_support!`.
Base.@nospecializeinfer function _missing_model_hooks(args, call, solver_mode::Symbol=:tsit5)::Vector{String}
    @nospecialize
    U, P = call.state, call.params
    tick(T) = Tuple{T, U, P, Float64, Int}
    sampled(f, T) = hasmethod(f, Tuple{T, SimulationModel.StateSample, SimulationModel.EnvironmentSample, Float64})
    controlled(f, T) = hasmethod(f, Tuple{T, SimulationModel.StateSample, P, Float64})
    problems = String[]
    for (k, model) in enumerate(args.guidance_model.guidance_effectors)
        hasmethod(SimulationModel.update_guidance!, tick(typeof(model))) ||
            push!(problems, _missing_hook_line("guidance_model.guidance_effectors[$k]", "guidance_model", model,
                SimulationModel.update_guidance!, "update_guidance!(model, u, p, t::Float64, spacecraft_index::Int)"))
    end
    for (k, model) in enumerate(args.navigation_model.navigation_effectors)
        hasmethod(SimulationModel.update_navigation!, tick(typeof(model))) ||
            push!(problems, _missing_hook_line("navigation_model.navigation_effectors[$k]", "navigation_model", model,
                SimulationModel.update_navigation!, "update_navigation!(model, u, p, t::Float64, spacecraft_index::Int)"))
    end
    for (k, model) in enumerate(args.control_model.control_effectors)
        location = "control_model.control_effectors[$k]"
        T = typeof(model)
        hasmethod(SimulationModel.update_control!, tick(T)) ||
            push!(problems, _missing_hook_line(location, "control_model", model, SimulationModel.update_control!,
                "update_control!(model, u, p, t::Float64, spacecraft_index::Int)"))
        # The dynamics read a `:mounted` effector's wrench from its mounted
        # actuators and never call control_wrench on it.
        mode = SimulationModel.actuation_mode(model)
        mode === :mounted && continue
        controlled(SimulationModel.control_wrench, T) && continue
        push!(problems, _missing_hook_line(location, "control_model", model, SimulationModel.control_wrench,
            "control_wrench(model, x::StateSample, p, t::Float64), which the dynamics call in actuation_mode $(repr(mode))"))
    end
    for (k, model) in enumerate(args.dynamics_model.dynamic_effectors)
        location = "dynamics_model.dynamic_effectors[$k]"
        T = typeof(model)
        if model isa SimulationModel.ScopedEffector
            # run_simulation resolves scoped entries before this check; a run set
            # up by hand has to resolve them itself.
            push!(problems, "$location is a scoped entry, which run_simulation resolves when the run starts " *
                "(SimulationEngine._resolve_effector_scopes); the right-hand side never evaluates it.")
            continue
        end
        if solver_mode === :gravity_backbone_split
            # This mode evaluates an effector only through the backbone hook its
            # declaration names; its own validation refuses an effector that
            # declares neither structure.
            core = SimulationModel.gravity_backbone_acceleration_ii
            SimulationModel.gravity_backbone_structure(model) === :position_only_static_gravity && !sampled(core, T) &&
                push!(problems, _missing_hook_line(location, "dynamics_model.dynamic_effectors", model, core,
                    "gravity_backbone_acceleration_ii(model, x::StateSample, env::EnvironmentSample, t::Float64), which its :position_only_static_gravity declaration needs"))
            kick = SimulationModel.gravity_backbone_kick_acceleration_ii
            SimulationModel.gravity_backbone_kick_structure(model) === :velocity_kick_explicit && !sampled(kick, T) &&
                push!(problems, _missing_hook_line(location, "dynamics_model.dynamic_effectors", model, kick,
                    "gravity_backbone_kick_acceleration_ii(model, x::StateSample, env::EnvironmentSample, t::Float64), which its :velocity_kick_explicit declaration needs"))
            continue
        end
        # The dynamics call `wrench` for the sampled arguments. The harmonics
        # model has `wrench`; the dynamics evaluate it through its own
        # preallocated kernel instead.
        sampled(SimulationModel.wrench, T) && continue
        # A model that opts into the per-link kernel is evaluated through
        # link_wrench, and needs no `wrench`, when the run applies live-pose
        # loads to articulated spacecraft: a run with one articulated spacecraft
        # has only articulated spacecraft (`_validate_articulated_spacecraft!`).
        # Any other run evaluates it through `wrench`.
        per_link = SimulationModel.link_wrench_capable(model)
        per_link && _per_link_kernel_run(args) && continue
        push!(problems, _missing_hook_line(location, "dynamics_model.dynamic_effectors", model, SimulationModel.wrench,
            "wrench(model, x::StateSample, env::EnvironmentSample, t::Float64)" * (per_link ?
                ", which this run calls because it does not apply live-pose loads to articulated spacecraft " *
                "(SimulationSettings.articulated_live_pose_loads), where link_wrench would serve" : "")))
    end
    density_model = args.environment_model.density_model
    hasmethod(SimulationModel.getDensity, Tuple{typeof(density_model), Float64, Float64, Float64, Float64, Bool, P}) ||
        push!(problems, _missing_hook_line("environment_model.density_model", "environment_model.density_model", density_model,
            SimulationModel.getDensity, "getDensity(model, h, lat, lon, el_time, wind::Bool, p), the form with `p` that the run calls"))
    return problems
end

Base.@nospecializeinfer function _validate_model_hooks!(args, u0, p, solver_mode::Symbol=:tsit5)
    @nospecialize
    problems = _missing_model_hooks(args, _hook_call_types(u0, p), solver_mode)
    isempty(problems) && return nothing
    throw(ArgumentError(
        "The run calls methods these models do not have:\n" *
        join(("  - " * line for line in problems), "\n") *
        "\nAdd each one as a method of the SpaceAGORA function of that name, for the model's type."
    ))
end

# Not part of the canonical override set: honour the process environment inside an
# active SimulationEngineConfig scope too, so the documented switch works in every run.
@inline _density_without_aero_warning_enabled() =
    _engine_env_get_with_env_fallback("SPACEAGORA_WARN_DENSITY_WITHOUT_AERO", "1") == "1"

# An effector consumes the atmosphere either as one of the built-in aero types
# or by declaring environment_requirements(model).atmosphere = true (the public
# extension hook) — concrete-type recognition alone would misfire on custom
# drag effectors defined outside the engine.
@inline function _any_effector_consumes_atmosphere(dynamic_effectors::Tuple)::Bool
    SimulationModel.SimulationCallbacks._uses_atmospheric_dynamic_effector(dynamic_effectors) && return true
    @inbounds for effector in dynamic_effectors
        SimulationModel.environment_requirements(effector).atmosphere && return true
    end
    return false
end

# A density model only produces forces through an atmosphere-consuming dynamic
# effector; without one the atmosphere feeds heating only. Configuring a
# non-vacuum density model with no such effector has historically produced
# silently drag-free studies, so surface it loudly. Not an error:
# density-without-drag is a legitimate heating/diagnostics configuration
# (e.g. the GRAM quickstart example); those runs can silence the diagnostic
# with SPACEAGORA_WARN_DENSITY_WITHOUT_AERO=0.
Base.@nospecializeinfer function _warn_density_without_atmospheric_effector(args)
    @nospecialize
    _density_without_aero_warning_enabled() || return nothing
    density_model = args.environment_model.density_model
    if density_model isa SimulationModel.EnvironmentModels.NoAtmosphereModel
        return nothing
    end
    if _any_effector_consumes_atmosphere(args.dynamics_model.dynamic_effectors)
        return nothing
    end
    @warn(
        "environment_model.density_model=$(nameof(typeof(density_model))) is set but " *
        "no effector in dynamics_model.dynamic_effectors consumes the atmosphere " *
        "(built-in AerodynamicCoefficient* models, or a custom effector declaring " *
        "environment_requirements(model).atmosphere = true): the atmosphere will affect " *
        "heating only and NO aerodynamic force will ever be applied. " *
        "Add an aerodynamic effector if this run is meant to model drag.",
        maxlog = 1
    )
    return nothing
end

Base.@nospecializeinfer function _validate_ephemerides_support!(args)
    @nospecialize
    ephemerides_model = args.environment_model.ephemerides_model
    if ephemerides_model isa SimulationModel.SimpleEphemeridesModel
        if _has_active_nbody_effector(args.dynamics_model.dynamic_effectors)
            throw(ArgumentError(
                "SimpleEphemeridesModel does not support third-body ephemerides: active N-body gravity " *
                "effectors and models declaring environment_requirements(model).third_body_names need them. " *
                "Use SpiceEphemeridesModel() for third-body runs."
            ))
        end
        if _has_active_srp_effector(args.dynamics_model.dynamic_effectors)
            throw(ArgumentError(
                "SimpleEphemeridesModel does not support solar-radiation-pressure ephemerides. " *
                "Use SpiceEphemeridesModel() for SRP-enabled runs."
            ))
        end
    end
    return nothing
end

Base.@nospecializeinfer function _initialize_heat_rate_buffers!(p)
    @nospecialize
    n_sats = length(p.args.dynamics_model.spacecraft)
    if length(p.shared_buffers.heat_rates) != n_sats
        resize!(p.shared_buffers.heat_rates, n_sats)
    end
    @inbounds for i in 1:n_sats
        n_links = length(p.args.dynamics_model.spacecraft[i].links)
        rates = p.shared_buffers.heat_rates[i]
        if !(rates isa Vector{Float64})
            rates = Float64[]
            p.shared_buffers.heat_rates[i] = rates
        end
        if length(rates) != n_links
            resize!(rates, n_links)
        end
        fill!(rates, 0.0)
    end
    return nothing
end

@inline function _gram_per_sat_instances_enabled()::Bool
    raw = lowercase(strip(_engine_env_get("SPACEAGORA_GRAM_PER_SAT_INSTANCES", "0")))
    if raw in ("1", "true", "yes", "on")
        return true
    elseif raw in ("0", "false", "no", "off")
        return false
    end
    throw(ArgumentError(
        "Invalid SPACEAGORA_GRAM_PER_SAT_INSTANCES='$raw'. Use one of: 1/0, true/false, yes/no, on/off."
    ))
end

@inline function _parse_positive_float_env(name::String, default::Float64)::Float64
    raw = strip(_engine_env_get(name, string(default)))
    parsed = try
        parse(Float64, raw)
    catch
        throw(ArgumentError("$name must be a floating-point value, got '$raw'"))
    end
    parsed > 0.0 || throw(ArgumentError("$name must be > 0.0, got $parsed"))
    return parsed
end

@inline function _parse_unit_float_env(name::String, default::Float64)::Float64
    raw = strip(_engine_env_get(name, string(default)))
    parsed = try
        parse(Float64, raw)
    catch
        throw(ArgumentError("$name must be a floating-point value, got '$raw'"))
    end
    (0.0 < parsed <= 1.0) || throw(ArgumentError("$name must satisfy 0.0 < value <= 1.0, got $parsed"))
    return parsed
end

@inline function _parse_nonnegative_int_env(name::String, default::Int)::Int
    raw = strip(_engine_env_get(name, string(default)))
    parsed = try
        parse(Int, raw)
    catch
        throw(ArgumentError("$name must be an integer value, got '$raw'"))
    end
    parsed >= 0 || throw(ArgumentError("$name must be >= 0, got $parsed"))
    return parsed
end

@inline function _srp_ephemeris_cache_enabled()::Bool
    return SimulationModel.ParallelPolicy.parse_bool_env("SPACEAGORA_SRP_EPHEMERIS_CACHE", true)
end

@inline function _srp_ephemeris_cache_dt_s()::Float64
    return _parse_positive_float_env("SPACEAGORA_SRP_EPHEMERIS_CACHE_DT_S", 30.0)
end

@inline function _srp_ephemeris_cache_max_samples()::Int
    return SimulationModel.ParallelPolicy.parse_thread_threshold_env("SPACEAGORA_SRP_EPHEMERIS_CACHE_MAX_SAMPLES", 200_000)
end

@inline function _nbody_ephemeris_cache_enabled()::Bool
    return SimulationModel.ParallelPolicy.parse_bool_env("SPACEAGORA_NBODY_EPHEMERIS_CACHE", true)
end

@inline function _nbody_ephemeris_cache_dt_s()::Float64
    return _parse_positive_float_env("SPACEAGORA_NBODY_EPHEMERIS_CACHE_DT_S", 30.0)
end

@inline function _nbody_ephemeris_cache_max_samples()::Int
    return SimulationModel.ParallelPolicy.parse_thread_threshold_env("SPACEAGORA_NBODY_EPHEMERIS_CACHE_MAX_SAMPLES", 200_000)
end

@inline function _planet_frame_cache_enabled()::Bool
    return SimulationModel.ParallelPolicy.parse_bool_env("SPACEAGORA_PLANET_FRAME_CACHE", true)
end

@inline function _planet_frame_cache_dt_s()::Float64
    return _parse_positive_float_env("SPACEAGORA_PLANET_FRAME_CACHE_DT_S", 30.0)
end

@inline function _planet_frame_cache_max_samples()::Int
    return SimulationModel.ParallelPolicy.parse_thread_threshold_env("SPACEAGORA_PLANET_FRAME_CACHE_MAX_SAMPLES", 400_000)
end

@inline function _spice_rhs_memo_enabled()::Bool
    return SimulationModel.ParallelPolicy.parse_bool_env("SPACEAGORA_SPICE_RHS_MEMO", true)
end

@inline function _ephemeris_reuse_enabled()::Bool
    return SimulationModel.ParallelPolicy.parse_bool_env("SPACEAGORA_EPHEMERIS_CACHE_REUSE", true)
end

@inline function _ephemeris_reuse_max_entries()::Int
    return _parse_nonnegative_int_env("SPACEAGORA_EPHEMERIS_CACHE_REUSE_MAX_ENTRIES", 32)
end

@inline function _cache_time_key(x::Float64)::Int64
    return round(Int64, x * 1e6)
end

@inline function _planet_transform_key(planet)::NTuple{9, Int64}
    return (
        round(Int64, planet.ω[1] * 1e12),
        round(Int64, planet.ω[2] * 1e12),
        round(Int64, planet.ω[3] * 1e12),
        round(Int64, planet.α * 1e12),
        round(Int64, planet.δ * 1e12),
        round(Int64, planet.Rp_e * 1e6),
        round(Int64, planet.Rp_p * 1e6),
        round(Int64, planet.Rp_m * 1e6),
        round(Int64, planet.μ * 1e-6),
    )
end

@inline function _body_query_names_reuse_key(body_query_names::AbstractVector{String})::String
    return join(body_query_names, '\0')
end

# The ephemerides model's part of the planet-frame reuse key. The built-in keys
# keep their strings, so the built-in models reuse exactly as before. Any other
# key is printed whole, its tag included, so a key of any length works and two
# keys that differ only in the tag do not share a cache. A printed tuple starts
# with "(", so it never equals a built-in string. `===` rather than `==`, so a key
# holding `missing` cannot make the comparison fail.
@inline function _ephemerides_model_reuse_key(ephemerides_model)::String
    cache_key = SimulationModel.ephemerides_cache_key(ephemerides_model)
    if cache_key === (:spice,)
        return "spice"
    end
    if cache_key isa Tuple{Symbol, Int64, Int64} && cache_key[1] === :simple
        return "simple:$(cache_key[2]):$(cache_key[3])"
    end
    return repr(cache_key)
end

@inline function _srp_ephemeris_reuse_key(primary_body_name::String, et_start::Float64, mission_end_s::Float64, dt_s::Float64)::SRPEphemerisReuseKey
    return (
        primary_body_name,
        _cache_time_key(et_start),
        _cache_time_key(mission_end_s),
        _cache_time_key(dt_s)
    )
end

@inline function _nbody_ephemeris_reuse_key(primary_body_name::String, body_query_names::Vector{String}, et_start::Float64, mission_end_s::Float64, dt_s::Float64)::NBodyEphemerisReuseKey
    return (
        primary_body_name,
        _body_query_names_reuse_key(body_query_names),
        _cache_time_key(et_start),
        _cache_time_key(mission_end_s),
        _cache_time_key(dt_s)
    )
end

@inline function _planet_frame_ephemeris_reuse_key(planet, ephemerides_model, et_start::Float64, mission_end_s::Float64, dt_s::Float64)::PlanetFrameEphemerisReuseKey
    return (
        string(planet.name),
        _ephemerides_model_reuse_key(ephemerides_model),
        _planet_transform_key(planet),
        _cache_time_key(et_start),
        _cache_time_key(mission_end_s),
        _cache_time_key(dt_s)
    )
end

@inline function _ephemeris_reuse_lookup(cache::AbstractDict{K, T}, key::K) where {K, T}
    return lock(_EPHEMERIS_REUSE_LOCK) do
        get(cache, key, nothing)
    end
end

@inline function _ephemeris_reuse_store!(cache::AbstractDict{K, T}, key::K, value::T, max_entries::Int)::T where {K, T}
    return lock(_EPHEMERIS_REUSE_LOCK) do
        existing = get(cache, key, nothing)
        if existing !== nothing
            return existing
        end
        if max_entries <= 0
            return value
        end
        if length(cache) >= max_entries
            oldest = first(keys(cache))
            delete!(cache, oldest)
        end
        cache[key] = value
        return value
    end
end

@inline function _ephemeris_explicit_cache_store!(cache::AbstractDict{K, T}, key::K, value::T; replace::Bool=false)::T where {K, T}
    return lock(_EPHEMERIS_REUSE_LOCK) do
        if !replace
            existing = get(cache, key, nothing)
            if existing !== nothing
                return existing
            end
        end
        cache[key] = value
        return value
    end
end

function _clear_ephemeris_reuse_cache!()
    lock(_EPHEMERIS_REUSE_LOCK) do
        empty!(_SRP_EPHEMERIS_REUSE_CACHE)
        empty!(_NBODY_EPHEMERIS_REUSE_CACHE)
        empty!(_PLANET_FRAME_EPHEMERIS_REUSE_CACHE)
        empty!(_NBODY_EPHEMERIS_PREWARMED_CACHE)
    end
    return nothing
end

@inline function _has_active_srp_effector(dynamic_effectors::Tuple)::Bool
    @inbounds for effector in dynamic_effectors
        if effector isa SimulationModel.SolarRadiationPressureModel
            # Preserve the cannonball model's zero-area and IR-only exemptions.
            effector.A > 0.0 && (effector.direct || effector.albedo) && return true
        elseif SimulationModel.environment_requirements(effector).solar
            return true
        end
    end
    return false
end

@inline function _is_nbody_effector_like(effector)::Bool
    return effector isa SimulationModel.NBodyGravityModel ||
           (hasproperty(effector, :body_names) && hasproperty(effector, :primary_body_name))
end

@inline function _effector_parallel_mode()::Symbol
    return SimulationModel.ParallelPolicy.policy_mode(:effector)
end

@inline function _rhs_batch_parallel_mode()::Symbol
    return SimulationModel.ParallelPolicy.policy_mode(:rhs_batch)
end

@inline function _rhs_batch_thread_threshold()::Int
    return SimulationModel.ParallelPolicy.parse_thread_threshold_env("SPACEAGORA_RHS_BATCH_THREAD_THRESHOLD", 16)
end

@inline function _rhs_batch_parallel_enabled(env::SimulationModel.RhsPlanEnvConfig, num_spacecraft::Int)::Bool
    mode = env.batch_parallel_mode
    if mode == :off
        return false
    elseif mode == :on
        return true
    end
    return num_spacecraft >= env.batch_thread_threshold && Polyester.num_cores() > 1
end

"""
    _rhs_batch_workers(p) -> Int

Threads the satellite_batch RHS may fan its Polyester loop across: the
physical cores, bounded by this solve's inner thread budget.

The loop used to size itself from `Polyester.num_cores()` alone, so every
sample of a threaded outer campaign with >= 16 spacecraft ran its RHS across
every core beside its siblings doing the same -- nested oversubscription by
construction, invisible to the plan (whose satellite_batch allotment is always
1) and to the budget the campaign advertised. Measured on B15 mcgrid_32sat_4mc,
four concurrent samples at 12 threads: 4.9 s per sample, against 0.63 s for the
same sample alone; the CPU profile of the concurrent run is Polyester batch
dispatch and ThreadingUtilities spin-waits. Bounded by the share, four
3-wide batches use the same 12 cores without contention.

With no budget advertised the bound is the pool, i.e. `num_cores` as before,
so a single simulation is unchanged -- unless the calibration pinned a
`satellite_batch` plan with an allotment above 1, which is its measured width
for this shape (rhs_calibration's batch rungs) and bounds the loop too.
"""
@inline function _rhs_batch_workers(p)::Int
    penv = _policy_env_config(p)
    budget = penv === nothing ?
        SimulationModel.ParallelPolicy.effective_inner_thread_budget() : penv.inner_thread_budget
    width = budget
    if p !== nothing && hasproperty(p, :shared_buffers)
        pinned = p.shared_buffers.rhs_plan_override[]
        if pinned !== nothing && pinned.mode === :satellite_batch && Int(pinned.allotment) > 1
            width = min(width, Int(pinned.allotment))
        end
    end
    return max(1, min(Polyester.num_cores(), width))
end

@inline function _rhs_batch_minbatch(p, num_items::Int)::Int
    return max(1, cld(max(1, num_items), _rhs_batch_workers(p)))
end

@inline function _rhs_batch_parallel_enabled(p, num_spacecraft::Int)::Bool
    return _rhs_batch_parallel_enabled(_rhs_env_config(p), num_spacecraft) && _rhs_batch_workers(p) > 1
end

@inline function _effector_thread_threshold()::Int
    return SimulationModel.ParallelPolicy.parse_thread_threshold_env("SPACEAGORA_EFFECTOR_THREAD_THRESHOLD", 2)
end

@inline function _effector_max_threads()::Int
    return SimulationModel.ParallelPolicy.parse_thread_threshold_env("SPACEAGORA_EFFECTOR_MAX_THREADS", 4)
end

@inline function _effector_outer_parallel_hint()::Bool
    return SimulationModel.ParallelPolicy.outer_parallel_active()
end

@inline function _effector_allow_with_outer()::Bool
    return SimulationModel.ParallelPolicy.parse_bool_env("SPACEAGORA_EFFECTOR_PARALLEL_ALLOW_WITH_OUTER", false)
end

@inline function _effector_heavy_only()::Bool
    return SimulationModel.ParallelPolicy.parse_bool_env("SPACEAGORA_EFFECTOR_PARALLEL_HEAVY_ONLY", true)
end

@inline function _effector_cost_ns_per_item_default()::Float64
    return _parse_positive_float_env("SPACEAGORA_EFFECTOR_COST_NS_PER_ITEM_DEFAULT", 2.5e4)
end

@inline function _effector_cost_min_samples()::Int
    return SimulationModel.ParallelPolicy.parse_thread_threshold_env("SPACEAGORA_EFFECTOR_COST_MIN_SAMPLES", 4)
end

@inline function _effector_cost_ema_alpha()::Float64
    return _parse_unit_float_env("SPACEAGORA_EFFECTOR_COST_EMA_ALPHA", 0.2)
end

@inline function _rhs_flat_packet_target_min_ns()::Float64
    return _parse_positive_float_env("SPACEAGORA_RHS_FLAT_PACKET_TARGET_MIN_NS", 2.5e4)
end

@inline function _rhs_flat_packet_scheduler_mode()::Symbol
    return SimulationModel.ParallelPolicy.parse_parallel_mode_env("SPACEAGORA_RHS_FLAT_PACKET_SCHEDULER"; default="auto")
end

@inline function _rhs_flat_packet_min_items()::Int
    return SimulationModel.ParallelPolicy.parse_thread_threshold_env("SPACEAGORA_RHS_FLAT_PACKET_MIN_ITEMS", 128)
end

@inline function _rhs_flat_packet_work_ns_threshold()::Float64
    return _parse_positive_float_env("SPACEAGORA_RHS_FLAT_PACKET_WORK_NS_THRESHOLD", 5.0e6)
end

@inline function _rhs_flat_packet_heterogeneity_threshold()::Float64
    return _parse_positive_float_env("SPACEAGORA_RHS_FLAT_PACKET_HETEROGENEITY_THRESHOLD", 3.0)
end

@inline function _rhs_flat_packet_overhead_disable_ratio()::Float64
    return _parse_unit_float_env("SPACEAGORA_RHS_FLAT_PACKET_OVERHEAD_DISABLE_RATIO", 0.10)
end

@inline function _rhs_flat_packet_overhead_min_samples()::Int
    return SimulationModel.ParallelPolicy.parse_thread_threshold_env("SPACEAGORA_RHS_FLAT_PACKET_OVERHEAD_MIN_SAMPLES", 4)
end

@inline function _rhs_effector_cost_min_samples()::Int
    return SimulationModel.ParallelPolicy.parse_thread_threshold_env("SPACEAGORA_RHS_EFFECTOR_COST_MIN_SAMPLES", 4)
end

@inline function _effector_work_ns_per_worker_threshold()::Float64
    return _parse_positive_float_env("SPACEAGORA_EFFECTOR_WORK_NS_PER_WORKER_THRESHOLD", 4.0e4)
end

@inline function _effector_outer_work_scale()::Float64
    return _parse_positive_float_env("SPACEAGORA_EFFECTOR_OUTER_WORK_SCALE", 1.5)
end

@inline function _effector_long_mission_threshold_s()::Float64
    return _parse_positive_float_env("SPACEAGORA_EFFECTOR_LONG_MISSION_THRESHOLD_S", 5400.0)
end

@inline function _effector_long_orbit_threshold()::Int
    return SimulationModel.ParallelPolicy.parse_thread_threshold_env("SPACEAGORA_EFFECTOR_LONG_ORBIT_THRESHOLD", 8)
end

const _CB = SimulationModel.SimulationCallbacks

# The original declaration for dynamic effectors, kept so existing
# `_dynamic_effector_threadsafe(::MyEffector) = true` methods keep working.
# Built-in effectors declare `concurrency` instead.
@inline _dynamic_effector_threadsafe(effector)::Bool =
    _CB.concurrency(effector) isa _CB.PerSpacecraft
_CB.concurrency(::SimulationModel.InverseSquaredGravityModel) = _CB.PerSpacecraft()
_CB.concurrency(::SimulationModel.GravityGradientTorqueModel) = _CB.PerSpacecraft()
_CB.concurrency(::SimulationModel.InverseSquaredJ2GravityModel) = _CB.PerSpacecraft()
_CB.concurrency(::SimulationModel.NBodyGravityModel) = _CB.PerSpacecraft()
_CB.concurrency(::SimulationModel.GravitationalHarmonicsModel) = _CB.PerSpacecraft()
_CB.concurrency(::SimulationModel.SolarRadiationPressureModel) = _CB.PerSpacecraft()
# Box and mesh aerodynamic effectors write the same per-satellite drag/lift/
# cross slots. Only one writer may run in an effector queue.
_CB.concurrency(::SimulationModel.AerodynamicCoefficientfM) = _CB.PerSpacecraft(writes=(:aero_cache,))
_CB.concurrency(::SimulationModel.AerodynamicCoefficientMeshSurrogate) = _CB.PerSpacecraft(writes=(:aero_cache,))

# Interlink kinds that may run the interlink pass on workers
# (`_interlink_per_spacecraft`). Their `interlink_wrench` is a pure function of
# the two endpoint samples and the link's own immutable fields: it never reads
# another spacecraft's derivative or writes shared state, so spacecraft i's
# sum is the same on any worker. A user's kind stays `Serial` until it declares
# the same. A beam model of a user's is not known to be pure either, so only
# no beam and the built-in `GaussianBeam` are declared.
_CB.concurrency(::SimulationModel.LaserMomentumLink) = _CB.PerSpacecraft()
_CB.concurrency(::SimulationModel.LaserBeamLink{Nothing}) = _CB.PerSpacecraft()
_CB.concurrency(::SimulationModel.LaserBeamLink{<:SimulationModel.GaussianBeam}) = _CB.PerSpacecraft()
# Power and data links keep the default `link_force`, a constant zero.
_CB.concurrency(::SimulationModel.PowerBeamLink) = _CB.PerSpacecraft()
_CB.concurrency(::SimulationModel.DataLink) = _CB.PerSpacecraft()

# Tuple-specialized `all` and `count` rather than a `for` loop: iterating a
# heterogeneous tuple in a loop does not infer and boxed the tuple per call.
# (Past 32 effectors Base stops specializing on tuples, as the loop did.)
@inline function _dynamic_effectors_parallel_supported(dynamic_effectors::Tuple)::Bool
    all(_dynamic_effector_threadsafe, dynamic_effectors) || return false
    return count(e -> _CB.writes_resource(e, :aero_cache), dynamic_effectors) <= 1
end

@inline function _effector_shared_buffers(p)
    if p === nothing || !hasproperty(p, :shared_buffers)
        return nothing
    end
    return getproperty(p, :shared_buffers)
end

@inline function _effector_observed_cost_ns_per_item(env::SimulationModel.RhsPlanEnvConfig, shared_buffers)::Float64
    default_cost = env.effector_cost_ns_per_item_default
    shared_buffers === nothing && return default_cost
    if !(hasproperty(shared_buffers, :effector_cost_ns_per_item) && hasproperty(shared_buffers, :effector_cost_samples))
        return default_cost
    end
    samples = Int(getproperty(shared_buffers, :effector_cost_samples)[])
    estimate = Float64(getproperty(shared_buffers, :effector_cost_ns_per_item)[])
    if samples >= env.effector_cost_min_samples && isfinite(estimate) && estimate > 0.0
        return estimate
    end
    return default_cost
end

@inline function _effector_satellite_share_budget(num_sats::Int, budget::Int)::Int
    sat_concurrency = max(1, min(max(1, num_sats), max(1, budget)))
    return max(1, fld(max(1, budget), sat_concurrency))
end

@inline function _update_effector_cost_model!(
    shared_buffers,
    n_effectors::Int,
    elapsed_ns::Int64,
    allotment::Int
)::Nothing
    shared_buffers === nothing && return nothing
    if !(hasproperty(shared_buffers, :effector_cost_ns_per_item) && hasproperty(shared_buffers, :effector_cost_samples))
        return nothing
    end
    n_effectors > 0 || return nothing
    wall_elapsed = max(1.0, Float64(elapsed_ns))
    # Scale by allotment to keep a rough "work per effector" estimate across serial/threaded samples.
    sample_ns_per_item = wall_elapsed * max(1, allotment) / max(1, n_effectors)
    α = _rhs_env_config_from_buffers(shared_buffers).effector_cost_ema_alpha
    estimate_ref = getproperty(shared_buffers, :effector_cost_ns_per_item)
    samples_ref = getproperty(shared_buffers, :effector_cost_samples)
    previous = Float64(estimate_ref[])
    estimate_ref[] = if isfinite(previous) && previous > 0.0
        (1.0 - α) * previous + α * sample_ns_per_item
    else
        sample_ns_per_item
    end
    samples_ref[] = min(typemax(Int64), samples_ref[] + Int64(1))
    return nothing
end

function _ensure_rhs_effector_cost_model!(shared_buffers, n_effectors::Int)::Nothing
    shared_buffers === nothing && return nothing
    n_effectors >= 0 || return nothing
    if hasproperty(shared_buffers, :rhs_effector_cost_ns)
        costs = shared_buffers.rhs_effector_cost_ns[]
        if length(costs) < n_effectors
            old_len = length(costs)
            resize!(costs, n_effectors)
            @inbounds for idx in (old_len + 1):n_effectors
                costs[idx] = NaN
            end
        end
    end
    if hasproperty(shared_buffers, :rhs_effector_cost_samples)
        samples = shared_buffers.rhs_effector_cost_samples[]
        if length(samples) < n_effectors
            old_len = length(samples)
            resize!(samples, n_effectors)
            @inbounds for idx in (old_len + 1):n_effectors
                samples[idx] = Int64(0)
            end
        end
    end
    return nothing
end

@inline function _rhs_effector_observed_cost_ns(shared_buffers, eff_idx::Int, fallback_ns::Float64)::Float64
    shared_buffers === nothing && return fallback_ns
    if !(hasproperty(shared_buffers, :rhs_effector_cost_ns) && hasproperty(shared_buffers, :rhs_effector_cost_samples))
        return fallback_ns
    end
    costs = shared_buffers.rhs_effector_cost_ns[]
    samples = shared_buffers.rhs_effector_cost_samples[]
    if eff_idx <= length(costs) && eff_idx <= length(samples)
        estimate = Float64(costs[eff_idx])
        if samples[eff_idx] >= _rhs_env_config_from_buffers(shared_buffers).rhs_effector_cost_min_samples && isfinite(estimate) && estimate > 0.0
            return estimate
        end
    end
    return fallback_ns
end

function _update_rhs_effector_cost_model!(
    shared_buffers,
    eff_idx::Int,
    elapsed_ns::Float64,
)::Nothing
    shared_buffers === nothing && return nothing
    elapsed_ns > 0.0 || return nothing
    if !(hasproperty(shared_buffers, :rhs_effector_cost_ns) && hasproperty(shared_buffers, :rhs_effector_cost_samples))
        return nothing
    end
    _ensure_rhs_effector_cost_model!(shared_buffers, eff_idx)
    costs = shared_buffers.rhs_effector_cost_ns[]
    samples = shared_buffers.rhs_effector_cost_samples[]
    α = _rhs_env_config_from_buffers(shared_buffers).effector_cost_ema_alpha
    previous = costs[eff_idx]
    costs[eff_idx] = if isfinite(previous) && previous > 0.0
        (1.0 - α) * previous + α * elapsed_ns
    else
        elapsed_ns
    end
    samples[eff_idx] = min(typemax(Int64), samples[eff_idx] + Int64(1))
    return nothing
end

@inline function _dynamic_effector_thread_decision(
    args::SimulationConfiguration,
    p,
    dynamic_effectors::Tuple,
    num_sats::Int;
    active_sats::Int=num_sats
)
    return _dynamic_effector_thread_decision(
        _rhs_env_config(p), _policy_env_config(p), args, p, dynamic_effectors, num_sats;
        active_sats=active_sats
    )
end

@inline function _dynamic_effector_thread_decision(
    env::SimulationModel.RhsPlanEnvConfig,
    penv::Union{Nothing, SimulationModel.PolicyDecisionEnvConfig},
    args::SimulationConfiguration,
    p,
    dynamic_effectors::Tuple,
    num_sats::Int;
    active_sats::Int=num_sats
)
    mode = env.effector_parallel_mode
    n_effectors = length(dynamic_effectors)
    if n_effectors <= 1
        return (use_threads=false, allotment=1, mode=mode, policy_applied=false)
    end
    if !_dynamic_effectors_parallel_supported(dynamic_effectors)
        return (use_threads=false, allotment=1, mode=mode, policy_applied=false)
    end
    # A single satellite gains nothing from effector-level threading: a handful
    # of small evaluations per step cannot pay for the per-step task overhead
    # (measured 1.5 to 2x slower on a 12-core Mac and on the 4-vCPU CI runners,
    # September 2026). Evaluate serially unless threading is explicitly forced
    # on; the automatic policy only applies from two satellites up. The gate
    # reads the ACTIVE count: a constellation whose other spacecraft have
    # impacted is a single satellite from then on, and the configured count
    # would keep paying the task overhead for the survivor.
    if active_sats <= 1 && mode != :on
        return (use_threads=false, allotment=1, mode=mode, policy_applied=false)
    end

    outer_active = penv === nothing ? _effector_outer_parallel_hint() : penv.outer_parallel_active
    allow_with_outer = env.effector_allow_with_outer
    budget = penv === nothing ?
        SimulationModel.ParallelPolicy.effective_inner_thread_budget() : penv.inner_thread_budget
    share_budget = _effector_satellite_share_budget(num_sats, budget)
    if outer_active && allow_with_outer
        share_budget = max(1, fld(share_budget, 2))
    end
    inner_floor = (!outer_active && num_sats > 1 && budget > 1) ? min(2, budget) : 1
    max_allotment = min(env.effector_max_threads, budget, max(share_budget, inner_floor))

    shared_buffers = _effector_shared_buffers(p)
    per_effector_cost_ns = _effector_observed_cost_ns_per_item(env, shared_buffers)
    estimated_work_ns = per_effector_cost_ns * n_effectors
    work_per_worker_ns = estimated_work_ns / max(1, max_allotment)
    target_ns = env.effector_work_ns_per_worker_threshold * (outer_active ? env.effector_outer_work_scale : 1.0)
    heavy_work = work_per_worker_ns >= target_ns

    # Light work under heavy-only returns before the policy is consulted at all,
    # the same way n_effectors <= 1 and an unsupported effector set already do.
    #
    # thread_policy_decision now short-circuits its adaptive branch for this
    # case, but it still records a decision and stamps the context, which is two
    # telemetry lock acquisitions and ~20 field writes on a path that runs once
    # per RHS call. For a single spacecraft with two cheap effectors -- the
    # montecarlo_heavy_aerobraking shape -- that bookkeeping was most of what the
    # effector policy cost, on a workload where it can never enable threading:
    # num_items is 2, above the forced-region floor, so nothing cheaper caught
    # it. Turning the effector policy off entirely was worth 48% of wall time
    # there before this, and the answer it computes is `use_threads = false`
    # either way.
    #
    # policy_applied stays TRUE here, and that is not incidental. At the call
    # site `needs_timing = effector_decision.policy_applied` gates both the
    # elapsed-time measurement and `_update_effector_cost_model!`, which is what
    # feeds `_effector_observed_cost_ns_per_item` and therefore `heavy_work`
    # itself. Returning false would freeze the cost estimate: work classified
    # light once would never be re-measured, could never be reclassified heavy,
    # and the guard would latch permanently on its first observation. The other
    # early returns above can afford policy_applied=false because they describe
    # effector sets with no threading decision to make at all; this one describes
    # a decision whose input has to keep being measured.
    if env.effector_heavy_only && !heavy_work
        return (use_threads=false, allotment=1, mode=mode, policy_applied=true)
    end

    policy = SimulationModel.ParallelPolicy.thread_policy_decision(
        n_effectors, penv;
        mode=mode,
        threshold=env.effector_thread_threshold,
        heavy_work=heavy_work,
        heavy_only=env.effector_heavy_only,
        outer_active=outer_active,
        allow_with_outer=allow_with_outer,
        source=:dynamic_effectors,
    )
    allotment = min(policy.allotment, max_allotment)
    use_threads = policy.use_threads && allotment > 1
    return (use_threads=use_threads, allotment=use_threads ? allotment : 1, mode=mode, policy_applied=true)
end

@inline function _dynamic_effector_thread_decision(
    args::SimulationConfiguration,
    dynamic_effectors::Tuple,
    num_sats::Int
)
    return _dynamic_effector_thread_decision(args, nothing, dynamic_effectors, num_sats)
end

# Returns true when satellite-level batching occupies every available thread,
# making nested per-effector threading purely additive overhead.
@inline function _satellite_batch_saturates_pool(active_sats::Int, budget::Int)::Bool
    return active_sats >= budget && budget > 1
end

# Effectors whose flat-mode routing benefit satellite_batch cannot replicate at any
# thread count: harmonics gets the per-satellite pre-pass across the whole
# satellite batch (satellite_batch's Polyester loop instead calls the ordinary
# per-satellite Pines recursion once per satellite), and (J2-)inverse-square gravity
# gets a batched pre-pass specifically to avoid per-satellite Polyester dispatch
# overhead for a kernel too cheap to pay for it (_accumulate_invsq_flat_batch! /
# _accumulate_invsq_j2_flat_batch! in dynamics_rhs.jl). NBody/SRP are deliberately not
# included: satellite_batch already hoists their expensive shared ephemeris lookups
# via _prefill_shared_body_samples!, so it doesn't lose anything structural for those.
#
# This matters because n_effectors >= env.flat_min_effectors (default 3) below is
# gating flat-queue eligibility on "enough effector *types* to justify the queue",
# which has nothing to do with whether one of those effectors has an algorithmic
# benefit independent of effector count. A 2-effector harmonics+drag constellation
# (a common shape) would otherwise never reach the flat queue and would fall through
# to _satellite_batch_saturates_pool once active_sats >= budget, silently discarding
# the harmonics batch kernel's win even though it has nothing to do with effector count.
@inline function _rhs_flat_batch_privileged_effector(effector)::Bool
    effector isa SimulationModel.GravitationalHarmonicsModel && return true
    effector isa SimulationModel.InverseSquaredGravityModel && return !effector.gravity_gradient
    effector isa SimulationModel.InverseSquaredJ2GravityModel && return !effector.gravity_gradient
    return false
end

@inline _rhs_flat_has_batch_privileged_effector(dynamic_effectors::Tuple)::Bool =
    _any_effector(_rhs_flat_batch_privileged_effector, dynamic_effectors)

# Every effector in the stack is served by one of the flat route's
# pre-passes: the batchable kernels (`_accumulate_nbody_flat_batch!`,
# `_accumulate_srp_flat_batch!`, `_accumulate_invsq_flat_batch!`,
# `_accumulate_invsq_j2_flat_batch!`), the harmonics SIMD pre-pass, or the
# aerodynamic pre-pass (`_accumulate_aero_flat_batch!`, fM model without
# per-link atmosphere). For such a
# stack `_accumulate_dynamic_effectors_flat_slots!` returns inside the pre-passes
# (`_count_flat_queue_only_effectors(...) == 0`) and the per-(satellite, effector)
# work queue is never built, which is what makes the route safe to take at a
# thread allotment of one. The predicates are the ones the flat driver itself
# dispatches on, in dynamics_rhs.jl, so this cannot drift from what that driver
# actually pre-passes.
@inline function _rhs_all_prepass_effectors(dynamic_effectors::Tuple)::Bool
    isempty(dynamic_effectors) && return false
    return !_any_effector(dynamic_effectors) do effector
        !(_batchable_effector(effector) || _harmonics_prepass_effector(effector) || _aero_prepass_effector(effector))
    end
end

# Forces an effector decision to serial, preserving the mode/policy fields for
# telemetry while making it structurally impossible to enable nested effector
# threads under satellite_batch.
@inline function _with_serial_effector_decision(effector_decision)
    return (
        use_threads=false,
        allotment=1,
        mode=effector_decision.mode,
        policy_applied=effector_decision.policy_applied,
    )
end

@inline function _rhs_execution_mode_env()::Symbol
    forced = SimulationModel.ParallelPolicy.forced_plan().rhs_mode
    return forced === nothing ? :auto : forced
end

@inline function _rhs_final_assembly_direct_layout_enabled()::Bool
    return SimulationModel.ParallelPolicy.parse_bool_env("SPACEAGORA_RHS_FINAL_ASSEMBLY_DIRECT_LAYOUT", false)
end

@inline function _rhs_flat_min_sats()::Int
    return SimulationModel.ParallelPolicy.parse_thread_threshold_env("SPACEAGORA_EFFECTOR_FLAT_MIN_SATS", 24)
end

# The smallest constellation the auto route sends to the flat route at a given
# thread budget. At one thread a stack with harmonics crosses over well below
# the default floor: the batched coefficient sweep beats the per-satellite
# scalar kernel from 8 spacecraft on, and loses at 4. Measured at one thread,
# bit-identical final states, per sample or solve:
#
#   spacecraft                  4       8       16
#   harmonics L50, vacuum     0.51 s  0.97 s  1.95 s  per-satellite route
#                             0.57 s  0.52 s  0.82 s  flat route
#   harmonics L50 + fM aero   0.23 s  0.43 s  0.83 s  per-satellite route
#                             0.26 s  0.26 s  0.40 s  flat route
#
# (gravity_<n>sat_l50_vacuum_100000s and mcgrid_<n>sat_8mc_long, predictive.)
# Above one thread the default floor stays: it gates the flat route's worker
# team, which this measurement does not cover.
const _RHS_HARMONICS_FLAT_MIN_SATS_ONE_THREAD = 8

@inline function _rhs_flat_min_sats_at_budget(env, dynamic_effectors::Tuple, budget::Int)::Int
    budget <= 1 && _has_any_harmonics_effector(dynamic_effectors) || return env.flat_min_sats
    return min(env.flat_min_sats, _RHS_HARMONICS_FLAT_MIN_SATS_ONE_THREAD)
end

@inline function _rhs_flat_min_effectors()::Int
    return SimulationModel.ParallelPolicy.parse_thread_threshold_env("SPACEAGORA_EFFECTOR_FLAT_MIN_EFFECTORS", 3)
end

@inline function _rhs_flat_work_ns_threshold()::Float64
    return _parse_positive_float_env("SPACEAGORA_EFFECTOR_FLAT_WORK_NS_THRESHOLD", 2.0e5)
end

@inline function _rhs_flat_work_per_worker_ns_threshold()::Float64
    return _parse_positive_float_env("SPACEAGORA_RHS_FLAT_WORK_PER_WORKER_NS_THRESHOLD", 2.5e4)
end

@inline function _rhs_flat_cost_heterogeneity_threshold()::Float64
    return _parse_positive_float_env("SPACEAGORA_EFFECTOR_FLAT_COST_HETEROGENEITY_THRESHOLD", 3.0)
end

@inline function _rhs_flat_min_thread_budget()::Int
    return SimulationModel.ParallelPolicy.parse_thread_threshold_env(
        "SPACEAGORA_EFFECTOR_FLAT_MIN_THREAD_BUDGET",
        SimulationModel.ParallelPolicy.auto_thread_min_budget(),
    )
end

@inline function _rhs_harmonics_flat_experimental_enabled()::Bool
    return SimulationModel.ParallelPolicy.parse_bool_env("SPACEAGORA_HARMONICS_FLAT_EXPERIMENTAL", false)
end

@inline function _rhs_harmonics_batch_enabled()::Bool
    return SimulationModel.ParallelPolicy.parse_bool_env("SPACEAGORA_HARMONICS_BATCH_ENABLED", true) ||
        _rhs_harmonics_flat_experimental_enabled()
end

# Minimum satellites per worker for the harmonics pre-pass (worker efficiency floor).
# The formula workers = min(budget, fld(active_sats, floor)) automatically scales with
# both satellite count and thread budget.  Default 4: one AVX2 / half AVX-512 register
# width — enough for @turbo to have a full SIMD iteration while allowing 16 workers at
# 64 satellites (fld(64,4)=16) and 32 workers at 128 satellites (fld(128,4)=32).
# Raise to 8 if targeting AVX-512-only machines where 4-wide @turbo is suboptimal.
@inline function _rhs_harmonics_batch_min_sats_per_worker()::Int
    return SimulationModel.ParallelPolicy.parse_thread_threshold_env(
        "SPACEAGORA_HARMONICS_BATCH_MIN_SATS_PER_WORKER", 4
    )
end

# Satellites per worker the DEFAULT plan requires before it opens a flat
# worker team at the full thread budget.
#
# Not the same quantity as `_rhs_harmonics_batch_min_sats_per_worker` above,
# though the routing used to borrow it. That one is a SIMD slice floor: it sizes
# the harmonics pre-pass's per-worker slice and caps the kernel's worker count
# for ANY plan, including one the calibration sweep measured and pinned. This
# one only decides what the heuristic picks when nothing was calibrated, and it
# answers a different question -- not "is the slice wide enough for a SIMD
# iteration" but "is there enough work per RHS call to pay for the flat route".
#
# The flat route has a dispatch cost per RHS call. This floor gates the
# route, not its width: below it the default takes the satellite batch;
# above it the flat route keeps its existing width decision.
#
# The default is 64 satellites per worker. It is a heuristic admission
# threshold, not a guarantee that one route is fastest on every machine.
# See docs/architecture/rhs_heuristic_defaults.md for the current controls
# and the private archive reference for the original measurements.
@inline function _rhs_harmonics_flat_min_sats_per_worker()::Int
    return SimulationModel.ParallelPolicy.parse_thread_threshold_env(
        "SPACEAGORA_HARMONICS_FLAT_MIN_SATS_PER_WORKER", 64
    )
end

# The default's route test: does the constellation give every worker of a
# full-budget flat team at least the floor's worth of satellites.
#
# The spin-barrier dispatch exists to make exactly this per-call charge small,
# so the floor is not applied while the barrier is on (`spin`, from
# _spin_barrier_active) and that path keeps its previous behavior. ASSUMED, not
# measured here: the ladder above ran the default channel dispatch only. Under
# SPACEAGORA_HARMONICS_BATCH_SPIN_BARRIER=auto the solve times both arms, this
# routing included, and keeps the faster.
@inline function _rhs_flat_default_admits(env::SimulationModel.RhsPlanEnvConfig, active_sats::Int, budget::Int, spin::Bool)::Bool
    spin && return true
    return active_sats >= max(1, env.harmonics_flat_min_sats_per_worker) * max(1, budget)
end

# Whether this call runs with the spin barrier: see
# SimulationCallbacks._spin_barrier_active, shared with the callbacks' regions.
@inline _spin_barrier_active(p, env::SimulationModel.RhsPlanEnvConfig)::Bool =
    SimulationModel.SimulationCallbacks._spin_barrier_active(p, env)

# The harmonics batch can dispatch on every RHS evaluation, so enabling it
# inside an outer threaded campaign creates repeated nested worker teams.
# Default false, matching _effector_allow_with_outer, keeps that nesting an
# explicit choice. Historical contention evidence is in the private
# THREAD_ALLOCATION_AND_GRAM_CONCURRENCY_HANDOFF.md record (Finding 3),
# the private research archive, October 14, 2026 cleanup snapshot, original path
# benchmarks/studies/gram_mars_fix_and_constellation_scaling/.
@inline function _harmonics_batch_allow_with_outer()::Bool
    return SimulationModel.ParallelPolicy.parse_bool_env("SPACEAGORA_HARMONICS_BATCH_ALLOW_WITH_OUTER", false)
end

"""
    _snapshot_rhs_plan_env_config() -> SimulationModel.RhsPlanEnvConfig

Resolve every env-derived knob consulted by the per-RHS-call execution-plan
routing chain into a typed snapshot.  Built once at run_simulation setup
(inside any active SimulationEngineConfig override scope); hot paths read
plain struct fields via `_rhs_env_config(p)` instead of re-parsing ENV per
RHS evaluation.
"""
function _snapshot_rhs_plan_env_config()::SimulationModel.RhsPlanEnvConfig
    return SimulationModel.RhsPlanEnvConfig(
        _rhs_execution_mode_env(),
        _rhs_final_assembly_direct_layout_enabled(),
        _rhs_batch_parallel_mode(),
        _rhs_batch_thread_threshold(),
        _effector_parallel_mode(),
        _effector_thread_threshold(),
        _effector_max_threads(),
        _effector_allow_with_outer(),
        _effector_heavy_only(),
        _effector_cost_ns_per_item_default(),
        _effector_cost_min_samples(),
        _effector_cost_ema_alpha(),
        _effector_work_ns_per_worker_threshold(),
        _effector_outer_work_scale(),
        _rhs_flat_min_sats(),
        _rhs_flat_min_effectors(),
        _rhs_flat_work_ns_threshold(),
        _rhs_flat_work_per_worker_ns_threshold(),
        _rhs_flat_cost_heterogeneity_threshold(),
        _rhs_flat_min_thread_budget(),
        _rhs_harmonics_batch_enabled(),
        _rhs_harmonics_batch_min_sats_per_worker(),
        _rhs_harmonics_flat_min_sats_per_worker(),
        SimulationModel.ParallelPolicy.harmonics_batch_spin_barrier_mode(),
        _harmonics_batch_allow_with_outer(),
        _rhs_effector_cost_min_samples(),
        _rhs_flat_packet_target_min_ns(),
        _rhs_flat_packet_scheduler_mode(),
        _rhs_flat_packet_min_items(),
        _rhs_flat_packet_work_ns_threshold(),
        _rhs_flat_packet_heterogeneity_threshold(),
        _rhs_flat_packet_overhead_disable_ratio(),
        _rhs_flat_packet_overhead_min_samples(),
        _rhs_plan_step_cache_enabled(),
    )
end

# Run-scoped snapshot accessors.  Fall back to live ENV parsing when the
# snapshot is unset (hand-constructed ODEParams in unit tests / withenv
# probes) so read-ENV-at-use behavior is preserved outside run_simulation.
@inline function _rhs_env_config_from_buffers(shared_buffers)::SimulationModel.RhsPlanEnvConfig
    if shared_buffers !== nothing && hasproperty(shared_buffers, :rhs_env_config)
        cfg = shared_buffers.rhs_env_config[]
        cfg === nothing || return cfg
    end
    return _snapshot_rhs_plan_env_config()
end

@inline _rhs_env_config(p)::SimulationModel.RhsPlanEnvConfig =
    _rhs_env_config_from_buffers(_effector_shared_buffers(p))

@inline function _policy_env_config(p)::Union{Nothing, SimulationModel.PolicyDecisionEnvConfig}
    sb = _effector_shared_buffers(p)
    if sb !== nothing && hasproperty(sb, :policy_env_config)
        return sb.policy_env_config[]
    end
    return nothing
end

# Resolve all run-scoped env snapshots (policy, RHS plan, callbacks) onto the
# shared buffers.  Called once from run_simulation setup so every value is
# captured inside the active SimulationEngineConfig override scope; the RHS
# and callback hot paths then read plain struct fields.
# Whether this workload has anything for the router to adapt.
#
# A concretely-typed single-effector tuple has nothing. It does not box on
# iteration (findings doc §7.1 measures 0 bytes against 240 for a heterogeneous
# 3-tuple), and every candidate execution plan performs the same work in the
# same order, so there is no ranking for a sweep to discover and no per-call
# decision worth making. What the machinery costs on those shapes is measurable
# and large -- against the best static route on the 2026-09-01 benchmark run,
# R5 came in at +18% on heavy_4096sat_l50_1hr, +25% at twelve threads and +28%
# at eight on gravity_4096sat_l50_vacuum_1hr, all 1-tuple vacuum cases.
#
# Deliberately narrow: `length == 1`, not "concrete eltype". A homogeneous
# N-tuple also avoids boxing and the same reasoning would extend to it, but
# every case measured is a 1-tuple and widening the rule on reasoning alone is
# how a gate starts costing the wins it was built to protect. The wins are the
# same size as the losses here -- -22% and -40% on the 3-tuple cases -- so this
# has to be right rather than merely cautious.
#
# NOT ADDRESSED: atmo256_gram_surrogate_10min runs R5 at +67% against the best
# static route on a 2-tuple, and atmo256_exponential_10min runs it at -38% on
# the same tuple shape. One signal cannot separate those, so the surrogate
# regression is left standing rather than risking the exponential win.
# OFF BY DEFAULT, and that is a measured reversal of the design above.
#
# Flipping `adaptive_enabled` to false does NOT mean "do not adapt". Read
# `thread_policy_decision`: with the adaptive branch skipped and mode `:auto`,
# `desire` collapses to `max(1, budget)` and the allotment becomes the FULL
# thread budget unconditionally. So the gate did not stop the machinery
# choosing a width -- it pinned the width to the widest one available, which is
# the wrong direction on exactly these shapes. The benchmark ladders show their
# optimum at t4-t6, not t12.
#
# Measured on the 1-tuple gravity shape, paired and order-alternating, 15
# pairs: gate on lost 1-14 at a median ratio of 1.14, p = 0.0010. It made the
# case it was built to help 14% slower. On the 3-tuple case it correctly does
# not fire (10-5, p = 0.30, indistinguishable), so the predicate is right and
# the action is wrong.
#
# The action that matches the measured baseline is to force the inner callback
# and effector MODES to `:off` -- which is what the `full_smart_innermodes_off`
# ablation arm does, and what the static profiles the +18..28% regressions were
# measured against actually run. Those live in the callback and RHS-plan env
# snapshots, not in `PolicyDecisionEnvConfig`, so wiring it is a separate change
# from this one.
@inline function _adaptation_gate_enabled()::Bool
    return SimulationModel.ParallelPolicy.parse_bool_env("SPACEAGORA_ADAPTATION_GATE", false)
end

@inline function _adaptation_gated(args)::Bool
    _adaptation_gate_enabled() || return false
    effs = args.dynamics_model.dynamic_effectors
    length(effs) == 1 || return false
    return isconcretetype(eltype(effs))
end

Base.@nospecializeinfer function _initialize_runtime_env_config!(p)
    @nospecialize
    gated = _adaptation_gated(p.args)
    p.shared_buffers.adaptation_gated[] = gated
    p.shared_buffers.policy_env_config[] =
        SimulationModel.ParallelPolicy.snapshot_policy_decision_env(
            adaptive_override = gated ? false : nothing)
    # Capture the run's scoped policy context HERE, in the task that owns the
    # solve (execution.jl wraps this in with_policy_context), so observation
    # sites that run on worker tasks can find it. V2 only; `nothing` leaves
    # every caller on the shipped task-local lookup.
    penv = p.shared_buffers.policy_env_config[]
    p.shared_buffers.policy_context[] = (penv !== nothing && penv.policy_v2) ?
        SimulationModel.ParallelPolicy._active_policy_context() : nothing
    p.shared_buffers.rhs_env_config[] = _snapshot_rhs_plan_env_config()
    p.shared_buffers.callback_env_config[] = SimulationModel.SimulationCallbacks._snapshot_callback_env_config(p.args)
    return nothing
end

@inline function _rhs_flat_supported(dynamic_effectors::Tuple)::Bool
    if length(dynamic_effectors) == 1
        return (dynamic_effectors[1] isa SimulationModel.GravitationalHarmonicsModel &&
                _dynamic_effector_threadsafe(dynamic_effectors[1]) &&
                _rhs_harmonics_batch_enabled()) ||
            _rhs_single_invsq_flat_supported(dynamic_effectors)
    end
    return length(dynamic_effectors) > 1 && _dynamic_effectors_parallel_supported(dynamic_effectors)
end

@inline function _rhs_flat_supported(env::SimulationModel.RhsPlanEnvConfig, dynamic_effectors::Tuple)::Bool
    if length(dynamic_effectors) == 1
        return (dynamic_effectors[1] isa SimulationModel.GravitationalHarmonicsModel &&
                _dynamic_effector_threadsafe(dynamic_effectors[1]) &&
                env.harmonics_batch_enabled) ||
            _rhs_single_invsq_flat_supported(dynamic_effectors)
    end
    return length(dynamic_effectors) > 1 && _dynamic_effectors_parallel_supported(dynamic_effectors)
end

@inline function _rhs_single_harmonics_flat_supported(env::SimulationModel.RhsPlanEnvConfig, dynamic_effectors::Tuple)::Bool
    return length(dynamic_effectors) == 1 &&
        dynamic_effectors[1] isa SimulationModel.GravitationalHarmonicsModel &&
        _dynamic_effector_threadsafe(dynamic_effectors[1]) &&
        env.harmonics_batch_enabled
end

# Single-effector fast path for plain (J2-)inverse-square gravity, mirroring
# _rhs_single_harmonics_flat_supported. Unlike harmonics, there is no coefficient
# table to batch over — the payoff is routing around per-satellite Polyester
# dispatch entirely in favor of the serial batchable-effector pre-pass
# (_accumulate_invsq_flat_batch!/_accumulate_invsq_j2_flat_batch!), whose per-item
# cost is too small to ever amortise task-spawn overhead. Excluded when
# `gravity_gradient=true` since the batch kernel writes force only.
@inline function _rhs_single_invsq_flat_supported(dynamic_effectors::Tuple)::Bool
    length(dynamic_effectors) == 1 || return false
    effector = dynamic_effectors[1]
    return (effector isa SimulationModel.InverseSquaredGravityModel ||
            effector isa SimulationModel.InverseSquaredJ2GravityModel) &&
        !effector.gravity_gradient &&
        _dynamic_effector_threadsafe(effector)
end

@inline function _rhs_invsq_flat_min_sats()::Int
    return SimulationModel.ParallelPolicy.parse_thread_threshold_env("SPACEAGORA_INVSQ_FLAT_MIN_SATS", 8)
end

# The effector kinds that make a stack heavy and the range of its static costs,
# peeled over the tuple like `_any_effector`: (nbody, aero, harmonics, min, max).
@inline _effector_cost_summary(::Tuple{}, cost_ns_per_item_default::Float64) = (false, false, false, Inf, 0.0)
@inline function _effector_cost_summary(effectors::Tuple, cost_ns_per_item_default::Float64)
    effector = first(effectors)
    rest = _effector_cost_summary(Base.tail(effectors), cost_ns_per_item_default)
    cost = _rhs_effector_static_cost_ns(effector, cost_ns_per_item_default)
    return (rest[1] || effector isa SimulationModel.NBodyGravityModel,
        rest[2] || effector isa SimulationModel.AerodynamicCoefficientfM ||
            effector isa SimulationModel.AerodynamicCoefficientMeshSurrogate,
        rest[3] || effector isa SimulationModel.GravitationalHarmonicsModel,
        min(rest[4], cost), max(rest[5], cost))
end

# cost_ns_per_item_default is passed in rather than read from the environment:
# this runs inside _rhs_execution_plan_uncached, i.e. once per RHS call unless
# the plan step cache is enabled, and the env reader allocates 432 bytes per
# call. See _rhs_effector_static_cost_ns in dynamics_rhs.jl.
@inline function _rhs_effectors_have_heavy_or_heterogeneous_cost(
    dynamic_effectors::Tuple,
    heterogeneity_threshold::Float64,
    cost_ns_per_item_default::Float64
)::Bool
    has_nbody, has_aero, has_harmonics, min_cost, max_cost =
        _effector_cost_summary(dynamic_effectors, cost_ns_per_item_default)
    heterogeneity = max_cost / max(min_cost, 1.0)
    return has_nbody || has_aero || has_harmonics ||
        heterogeneity >= heterogeneity_threshold
end

# Default off: this is a new, not-yet-broadly-validated optimization (see
# rhs_plan_step_cache's docstring in runtime_types.jl for the mechanism). Every
# other perf-sensitive toggle in this file defaults to today's proven behavior
# and requires an explicit opt-in; this follows the same convention.
@inline function _rhs_plan_step_cache_enabled()::Bool
    return SimulationModel.ParallelPolicy.parse_bool_env("SPACEAGORA_RHS_PLAN_STEP_CACHE", false)
end

# Tried and reverted: routing _spacecraft_dynamics_flat_constellation_effector_queue!'s
# final per-satellite state-assembly pass (dynamics_rhs.jl) through
# threaded_foreach_persistent instead of plain threaded_foreach (which spawns a fresh
# Threads.@spawn/Threads.@sync task batch on every RHS call). Motivated by profiling a
# no_gram/512-sat/monolithic scenario: Julia's own multiq/work-stealing scheduler
# internals (multiq_deletemin, julia_multiq_check_empty) become a top-20 self-time
# cost at 8 threads that's absent at 4, and thread 1's utilization jumps from 28% to
# 64% between 4 and 8 threads -- well before any GRAM/lock/density-callback code is in
# the picture. Measured directly (SPACEAGORA_RHS_FLAT_ASSEMBLY_PERSISTENT_DISPATCH,
# same thread ladder, same scenario): correctness was clean (full test suite +
# trajectory parity), but the persistent-pool path was slower, not faster --
# 0.9x at 2 threads, 0.811x at 4 threads (worse at the previously-best point), ~1.0x
# at 8 (no help at all). This assembly loop's per-item work (assigning already-
# computed forces/torques into du) is cheap enough that the persistent pool's own
# dispatch overhead (locked pool lookup, channel-based wake signaling) costs more
# than plain Threads.@spawn for a payload this light. Root cause of the original
# 4-vs-8-thread regression is still open; this specific fix doesn't work.

# Thin caching wrapper around _rhs_execution_plan_uncached: when enabled, reuses
# the same routing decision across every solver stage within one accepted step
# instead of re-deriving it (active-satellite count, effector cost decision,
# routing heuristics) on every single stage call. See rhs_plan_step_cache's
# docstring (runtime_types.jl) for how/when the cache is invalidated.
# Clamp an inner width to what the native lock admits.
#
# A lock caps achievable speedup at 1/rho however wide the split, so width above
# that ceiling buys no throughput and adds contention. This is an Amdahl bound
# rather than a preference: it does not choose a width, it removes widths that
# cannot pay. Whatever chose the plan -- heuristic, sweep, or a pinned override
# -- keeps its choice below the ceiling.
#
# `satellite_batch` is exempt: its allotment of 1 means the whole inner budget
# (a sentinel, not a width), so writing a ceiling of 1 into it would widen the
# plan rather than clamp it; a calibrated batch rung above 1 is already the
# measured width and needs no ceiling.
@inline function _clamp_plan_to_lock_ceiling(plan, p)::SimulationModel.RhsExecutionPlan
    (p !== nothing && hasproperty(p, :shared_buffers)) || return plan
    ceiling = p.shared_buffers.rhs_width_ceiling[]
    ceiling >= plan.allotment && return plan
    plan.mode === :satellite_batch && return plan
    return merge(plan, (allotment = max(1, ceiling),))
end

@inline function _rhs_execution_plan(
    args::SimulationConfiguration,
    p,
    dynamic_effectors::Tuple,
    num_sats::Int
)::SimulationModel.RhsExecutionPlan
    if p !== nothing && hasproperty(p, :shared_buffers) && _rhs_env_config(p).plan_step_cache
        cached = p.shared_buffers.rhs_plan_step_cache[]
        cached === nothing || return cached
        plan = _articulated_plan_guard(_clamp_plan_to_lock_ceiling(
            _rhs_execution_plan_uncached(args, p, dynamic_effectors, num_sats), p), p)
        p.shared_buffers.rhs_plan_step_cache[] = plan
        return plan
    end
    return _articulated_plan_guard(_clamp_plan_to_lock_ceiling(
        _rhs_execution_plan_uncached(args, p, dynamic_effectors, num_sats), p), p)
end

@inline function _rhs_execution_plan_uncached(
    args::SimulationConfiguration,
    p,
    dynamic_effectors::Tuple,
    num_sats::Int
)::SimulationModel.RhsExecutionPlan
    env = _rhs_env_config(p)
    penv = _policy_env_config(p)
    forced_mode = env.execution_mode
    # Calibration override: return the pre-measured best plan without heuristic
    # routing. A forced RHS mode is the caller's statement of what to run, so a
    # cached or swept plan must not replace it.
    if forced_mode == :auto && p !== nothing && hasproperty(p, :shared_buffers)
        override = p.shared_buffers.rhs_plan_override[]
        override === nothing || return override
    end
    n_effectors = length(dynamic_effectors)
    active_sats = if p === nothing || !hasproperty(p, :is_active)
        num_sats
    else
        count(identity, p.is_active)
    end
    budget = penv === nothing ?
        SimulationModel.ParallelPolicy.effective_inner_thread_budget() : penv.inner_thread_budget
    outer_active = penv === nothing ?
        SimulationModel.ParallelPolicy.outer_parallel_active() : penv.outer_parallel_active
    # Compute the threading preference from the policy; route selection below may
    # override it via _with_serial_effector_decision when satellite_batch is chosen.
    effector_decision = _dynamic_effector_thread_decision(env, penv, args, p, dynamic_effectors, num_sats; active_sats=active_sats)

    # ── Forced modes ────────────────────────────────────────────────────────────
    # Satellite_batch and serial always disable inner effector threading:
    # the outer @batch loop already saturates available threads.
    if forced_mode == :serial
        return (
            mode=:serial,
            allotment=1,
            scheduler=:serial,
            dominant_axis=:serial,
            policy_applied=true,
            effector_decision=_with_serial_effector_decision(effector_decision),
        )
    elseif forced_mode == :satellite_batch
        return (
            mode=:satellite_batch,
            allotment=1,
            scheduler=:static,
            dominant_axis=:satellite,
            policy_applied=true,
            effector_decision=_with_serial_effector_decision(effector_decision),
        )
    elseif forced_mode == :per_satellite_effector_reduce
        return (
            mode=:per_satellite_effector_reduce,
            allotment=effector_decision.allotment,
            scheduler=:auto,
            dominant_axis=:per_satellite_inner_effector,
            policy_applied=true,
            effector_decision=effector_decision,
        )
    elseif forced_mode == :flat_constellation_effector_queue
        # Same nested-outer-split hazard as the auto-routed flat/harmonics
        # branches below -- a forced flat RHS mode
        # request is still subject to it, since this route fires every RHS
        # step and the other outer_parallel_active-aware call sites in this
        # codebase (density/control/thermal callbacks, dynamic effectors)
        # don't distinguish forced vs. auto requests either.
        if active_sats <= 1 || !_rhs_flat_supported(env, dynamic_effectors) || budget <= 1 ||
           (outer_active && !env.harmonics_batch_allow_with_outer)
            return (
                mode=:satellite_batch,
                allotment=1,
                scheduler=:static,
                dominant_axis=:satellite,
                policy_applied=true,
                effector_decision=_with_serial_effector_decision(effector_decision),
            )
        end
        return (
            mode=:flat_constellation_effector_queue,
            allotment=min(max(1, budget), max(active_sats * n_effectors, 1)),
            scheduler=:dynamic,
            dominant_axis=:flat_effector,
            policy_applied=true,
            effector_decision=_with_serial_effector_decision(effector_decision),
        )
    end

    # ── Auto routing ─────────────────────────────────────────────────────────────

    # Single-harmonics pre-pass: route through flat_constellation whenever the
    # constellation is large enough to give each worker at least min_sats_per_worker
    # satellites (viable_workers >= 2), or when running single-threaded (budget <= 1).
    # The pre-pass evaluates the satellites in contiguous worker slices with one
    # compiled harmonics kernel and shares the frame and coefficient lookups per
    # step, which costs less than Polyester @batch where every task pays the
    # per-satellite effector dispatch. The worker count is capped at
    # viable_workers inside _accumulate_harmonics_flat_batch!, so this routing is
    # safe at any thread budget.
    single_harmonics_flat = _rhs_single_harmonics_flat_supported(env, dynamic_effectors)
    flat_min_sats = _rhs_flat_min_sats_at_budget(env, dynamic_effectors, budget)
    if single_harmonics_flat && active_sats >= flat_min_sats && active_sats > 1
        # A higher-level campaign (or benchmark harness) already owns an outer
        # split -- this route fires on every RHS/ODE step, not once per
        # sample, so nesting its own multi-worker batch here would repeatedly
        # oversubscribe the same thread pool an already-blocked outer worker
        # is waiting on, throughout the whole integration (see
        # _harmonics_batch_allow_with_outer's docstring / Finding 3).
        #
        # The constraint that hazard imposes is "do not start a nested *thread*
        # split", not "take a different route": clamping this route's allotment
        # to 1 already satisfies it, because _accumulate_harmonics_flat_batch!
        # runs the pre-pass slice inline when n_workers <= 1 and
        # _spacecraft_dynamics_flat_constellation_effector_queue!'s
        # threaded_foreach degenerates to a serial loop at allotment 1 -- no
        # tasks are spawned on either path. Routing to :satellite_batch instead
        # (as this branch used to) is both single-threaded *and* ~4x slower for
        # harmonics constellations, because it gives up the batched kernel's
        # load-coefficients-once-per-(degree,order) sweep and has every
        # satellite re-traverse the coefficient table: measured 4918 vs 1216
        # us/RHS-call at 1024 sats / L50 / 1 thread, and the same ~4x ratio at
        # 64 and 256 sats. Since every parallel profile in the benchmark
        # harness asserts SPACEAGORA_OUTER_PARALLEL_ACTIVE=1 (including for
        # single-simulation constellation cases, where there is no outer split
        # at all), that penalty landed on every non-serial constellation
        # measurement whose thread budget did not trigger RHS calibration.
        outer_serialized = outer_active && !env.harmonics_batch_allow_with_outer
        spin = _spin_barrier_active(p, env)
        min_sats_floor = spin ? 1 : env.harmonics_batch_min_sats_per_worker
        viable_workers = fld(active_sats, max(1, min_sats_floor))
        if outer_serialized
            return (
                mode=:flat_constellation_effector_queue,
                allotment=1,
                scheduler=:dynamic,
                dominant_axis=:flat_effector,
                policy_applied=true,
                effector_decision=_with_serial_effector_decision(effector_decision),
            )
        end
        # At a budget of one the flat route spawns no tasks, so the width floor
        # has nothing to gate; it is taken for the batched coefficient sweep.
        if budget <= 1 || (viable_workers >= 2 && _rhs_flat_default_admits(env, active_sats, budget, spin))
            return (
                mode=:flat_constellation_effector_queue,
                allotment=min(max(1, budget), viable_workers),
                scheduler=:dynamic,
                dominant_axis=:flat_effector,
                policy_applied=true,
                effector_decision=_with_serial_effector_decision(effector_decision),
            )
        end
        # Below the floor the satellite batch, returned here rather than left to
        # fall through: the generic flat branch below would otherwise re-admit
        # the same full-width flat plan on its own work estimate.
        return (
            mode=:satellite_batch,
            allotment=1,
            scheduler=:static,
            dominant_axis=:satellite,
            policy_applied=true,
            effector_decision=_with_serial_effector_decision(effector_decision),
        )
    end

    # Single inverse-square (J2-)gravity fast path: the effector body is a few
    # FLOPs, far too cheap to ever amortise Polyester per-satellite task-spawn
    # overhead (unlike harmonics, there is no per-worker pre-pass slice to size —
    # the win is entirely from replacing satellite_batch's per-task effector
    # dispatch with a single serial pre-pass). Threading is reserved for the
    # subsequent per-satellite RHS-assembly pass, which every route (including
    # satellite_batch) already parallelizes.
    single_invsq_flat = _rhs_single_invsq_flat_supported(dynamic_effectors)
    if single_invsq_flat && active_sats >= _rhs_invsq_flat_min_sats() && active_sats > 1
        # Same nested-outer-split hazard as the harmonics-batch route above --
        # this also fires every RHS step and shares the same multi-worker flat
        # batch kernel -- and the same resolution: clamp the allotment to 1
        # rather than switching route, which keeps the serial batchable-effector
        # pre-pass this branch exists for.
        outer_serialized = outer_active && !env.harmonics_batch_allow_with_outer
        return (
            mode=:flat_constellation_effector_queue,
            allotment=outer_serialized ? 1 : min(max(1, budget), active_sats),
            scheduler=:dynamic,
            dominant_axis=:flat_effector,
            policy_applied=true,
            effector_decision=_with_serial_effector_decision(effector_decision),
        )
    end

    # Pre-pass-only stacks reach the batched route at one thread as well.
    #
    # The single-harmonics branch above already takes the flat route at
    # `budget <= 1`, and the reason it is safe there has nothing to do with the
    # stack having one effector: at allotment 1 the flat route spawns no tasks.
    # When every effector is pre-passed (harmonics, n-body, SRP, plain
    # inverse-square), `_accumulate_dynamic_effectors_flat_slots!` finishes
    # inside the two serial pre-passes and returns before the flat work queue is
    # built, `_accumulate_harmonics_flat_batch!` runs its slice inline at
    # `n_workers <= 1`, and the slot reduction and the final per-satellite
    # assembly both degenerate to serial loops (`thread_worker_count(..., 1) == 1`).
    # `outer_active` therefore needs no separate guard here the way it does on
    # the branches that can route a wider allotment.
    #
    # What the per-satellite route gives up on such a stack is the batched
    # coefficient sweep -- each (degree, order) loaded once for a slice of
    # spacecraft instead of once per spacecraft -- and the shared Sun/third-body
    # samples that `_accumulate_nbody_flat_batch!` and `_accumulate_srp_flat_batch!`
    # read once per derivative evaluation. Keeping eligible stacks on this
    # route preserves that shared work when a second pre-passed effector is added.
    # See docs/architecture/third_body_cost.md for the current routing constraints.
    #
    # The flat-route floor gates this for the same reason it gates the
    # single-harmonics branch: below it the batched sweep has too few
    # spacecraft to pay for the flat route's slot and state buffers.
    if budget <= 1 && active_sats > 1 && active_sats >= flat_min_sats &&
       _rhs_flat_supported(env, dynamic_effectors) &&
       _rhs_all_prepass_effectors(dynamic_effectors)
        return (
            mode=:flat_constellation_effector_queue,
            allotment=1,
            scheduler=:dynamic,
            dominant_axis=:flat_effector,
            policy_applied=true,
            effector_decision=_with_serial_effector_decision(effector_decision),
        )
    end

    # Safety: not enough satellites, threads, or thread-safe effectors for any
    # satellite-parallel path. For single-satellite cases with a thread budget,
    # the full budget is available for inner effector parallelism — preserve
    # the effector_decision rather than forcing it serial. For the budget<=1 or
    # non-flat-supported cases, serial is correct on both axes.
    if active_sats <= 1 || budget <= 1 || !_rhs_flat_supported(env, dynamic_effectors)
        inner_ed = (active_sats <= 1 && budget > 1) ?
            effector_decision : _with_serial_effector_decision(effector_decision)
        return (
            mode=:satellite_batch,
            allotment=1,
            scheduler=:static,
            dominant_axis=:satellite,
            policy_applied=inner_ed.policy_applied,
            effector_decision=inner_ed,
        )
    end

    # Flat queue requires a minimum thread budget to amortize channel/worker overhead.
    #
    # A pre-pass-only stack is exempt, for the reason the budget-one branch
    # above takes the flat route: its effectors are all served by the flat
    # route's pre-passes, so the per-(satellite, effector) queue whose overhead
    # this floor exists for is never built. The exemption keeps those batched
    # kernels available below the queue's thread floor. The stack still has to
    # pass the generic branch's work and satellites-per-worker admission checks.
    # See docs/architecture/rhs_heuristic_defaults.md for the current controls.
    if budget < env.flat_min_thread_budget && !_rhs_all_prepass_effectors(dynamic_effectors)
        return (
            mode=:satellite_batch,
            allotment=1,
            scheduler=:static,
            dominant_axis=:satellite,
            policy_applied=true,
            effector_decision=_with_serial_effector_decision(effector_decision),
        )
    end

    shared_buffers = _effector_shared_buffers(p)
    per_effector_cost_ns = _effector_observed_cost_ns_per_item(env, shared_buffers)
    estimated_total_work_ns   = per_effector_cost_ns * active_sats * n_effectors
    estimated_work_per_worker = estimated_total_work_ns / max(1, budget)
    # Flat queue is profitable only when total work is large AND each worker gets
    # enough to pay for dispatch/wakeup overhead (§5 per-worker gate).
    many_heavy_effectors = _rhs_effectors_have_heavy_or_heterogeneous_cost(
            dynamic_effectors,
            env.flat_cost_heterogeneity_threshold,
            env.effector_cost_ns_per_item_default,
        ) &&
        estimated_total_work_ns   >= env.flat_work_ns_threshold &&
        estimated_work_per_worker >= env.flat_work_per_worker_ns_threshold

    # The same per-call floor as the single-harmonics branch, for stacks the
    # ladder measured: harmonics plus aerodynamics crosses over between 32 and
    # 128 satellites per worker, as harmonics alone does. Stacks with a batched
    # pre-pass kernel (n-body, SRP, inverse-square) are exempt: the flat route
    # shares their ephemeris samples across the constellation, which the
    # satellite batch cannot, and nothing here measured them above one thread.
    # Under an enclosing outer split this branch already clamps to one worker
    # and the ladder measured single simulations only, so the floor is not
    # applied there either, and campaign routing is unchanged.
    flat_floor_ok = (outer_active && !env.harmonics_batch_allow_with_outer) ||
        _has_any_batchable_effector(dynamic_effectors) ||
        _rhs_flat_default_admits(env, active_sats, budget, _spin_barrier_active(p, env))
    if active_sats >= env.flat_min_sats &&
       (n_effectors >= env.flat_min_effectors || _rhs_flat_has_batch_privileged_effector(dynamic_effectors)) &&
       many_heavy_effectors && flat_floor_ok
        # Same nested-outer-split hazard as the harmonics-batch/single-invsq
        # routes above, same allotment-clamp resolution.
        outer_serialized = outer_active && !env.harmonics_batch_allow_with_outer
        return (
            mode=:flat_constellation_effector_queue,
            allotment=outer_serialized ? 1 : min(max(1, budget), active_sats * n_effectors),
            scheduler=:dynamic,
            dominant_axis=:flat_effector,
            policy_applied=true,
            effector_decision=_with_serial_effector_decision(effector_decision),
        )
    end

    # Satellite batch saturates the thread pool: every available thread handles at
    # least one satellite, so nested per-effector threads add only overhead.
    if _satellite_batch_saturates_pool(active_sats, budget)
        return (
            mode=:satellite_batch,
            allotment=1,
            scheduler=:static,
            dominant_axis=:satellite,
            policy_applied=true,
            effector_decision=_with_serial_effector_decision(effector_decision),
        )
    end

    # Few satellites, many threads: each satellite gets its own effector-reduce.
    #
    # This is the one auto route that keeps a threaded effector_decision, and
    # `_satellite_batch_saturates_pool` above is not a sufficient guard for it.
    # That predicate asks whether the satellite count reaches the budget; it
    # cannot see that the budget is the whole pool only because nothing is
    # splitting it. With no outer split advertised, a constellation below the
    # budget therefore lands here with the full pool, and the RHS dispatch then
    # runs a Polyester `@batch` over the satellites (dynamics_rhs.jl, gated on
    # `plan.mode != :serial` and `_rhs_batch_parallel_enabled`) while every
    # satellite inside it spawns its own effector team -- two nested splits of
    # one pool, per satellite, on every RHS call, with
    # `_accumulate_dynamic_effectors!` allocating a fresh `contributions` vector
    # for each of them.
    #
    # The condition that matters is whether the satellite axis is already
    # threaded, not whether an outer campaign declared itself: nesting is
    # nesting either way. Where the batch does not run -- a constellation under
    # `SPACEAGORA_RHS_BATCH_THREAD_THRESHOLD`, or a one-wide batch -- the
    # effector team is the only parallelism there is and is left alone.
    # Measured on 8 spacecraft at 12 threads with the batch forced on and the
    # heavy-work gate lifted (the only way to reach the nested path on that
    # shape), same process, alternating: 127.1 us and 341904 B per RHS call
    # nested against 98.9 us and 227936 B with the effectors serial.
    if _rhs_batch_parallel_enabled(env, num_sats) && _rhs_batch_workers(p) > 1
        return (
            mode=:per_satellite_effector_reduce,
            allotment=1,
            scheduler=:auto,
            dominant_axis=:per_satellite_inner_effector,
            policy_applied=effector_decision.policy_applied,
            effector_decision=_with_serial_effector_decision(effector_decision),
        )
    end
    return (
        mode=:per_satellite_effector_reduce,
        allotment=effector_decision.allotment,
        scheduler=:auto,
        dominant_axis=:per_satellite_inner_effector,
        policy_applied=effector_decision.policy_applied,
        effector_decision=effector_decision,
    )
end

# drag_cache/lift_cache/cross_cache in SaveCache all start as empty Vectors and grow
# lazily via _store_vector_cache!'s `resize!` (aerodynamic_wrench_models.jl). That's
# only safe called sequentially: AerodynamicCoefficientfM's wrench is dispatched
# across persistent worker threads by the flat-constellation-effector-queue route,
# so two satellites landing on different workers can both see the cache too short
# and both call `resize!` on the same shared Vector concurrently. Julia 1.12 catches
# this and throws ConcurrencyViolationError at small satellite counts; at larger
# counts (tighter timing races) it has corrupted memory badly enough to segfault
# instead. Pre-sizing to num_sats here, before any threaded dispatch can begin,
# means every per-satellite write lands on an already-appropriately-sized Vector at
# a distinct index, so the racy resize path is never reached.
Base.@nospecializeinfer function _initialize_save_cache_buffers!(p)::Nothing
    @nospecialize
    n_sats = length(p.args.dynamics_model.spacecraft)
    zero_vec = SVector{3, Float64}(0.0, 0.0, 0.0)
    for cache in (p.save_cache.drag_cache, p.save_cache.lift_cache, p.save_cache.cross_cache)
        if length(cache) != n_sats
            resize!(cache, n_sats)
        end
        fill!(cache, zero_vec)
    end
    return nothing
end

Base.@nospecializeinfer function _initialize_density_model_instances!(p)
    @nospecialize
    instances = p.shared_buffers.density_models
    empty!(instances)

    density_model = p.args.environment_model.density_model
    if !_gram_per_sat_instances_enabled() || !(
        density_model isa SimulationModel.EnvironmentModels.GRAMAtmosphereModel ||
        density_model isa SimulationModel.EnvironmentModels.GRAMAtmosphereModelSurrogate
    )
        return nothing
    end

    n_sats = length(p.args.dynamics_model.spacecraft)
    sizehint!(instances, n_sats)
    # Only the native GRAM wrapper reaches CSPICE; the surrogate is pure Julia.
    is_native_gram = density_model isa SimulationModel.EnvironmentModels.GRAMAtmosphereModel
    @inbounds for _ in 1:n_sats
        # One GRAM handle per satellite avoids sharing mutable native model state.
        instance = deepcopy(density_model)
        # Drive the one-time initialisation branch on THIS thread, before any
        # worker can touch the clone. A freshly constructed native GRAM
        # atmosphere reaches CSPICE on its first update() (EarthAtmosphere.cpp,
        # `if (initializing)` -> getDayOfYear / getStartTime -> timout_c), and
        # CSPICE shares a global call-trace stack, so N fresh clones taking that
        # branch concurrently corrupt trcpkg and abort the process with
        # SPICE(BADSUBSCRIPT). Steady-state calls never re-enter CSPICE, because
        # the injected ephemeris state covers them, so serialising just the first
        # call per instance is sufficient.
        #
        # _ensure_gram_isolated_pool! already does exactly this for the
        # per-worker pool, and that is what made the pool safe. This path never
        # got the same treatment, which is the likely mechanism behind
        # SPACEAGORA_GRAM_PER_SAT_INSTANCES=1 hanging or crashing under threads.
        # It matters here specifically because per-satellite instances -- not the
        # isolated pool -- are what the constellation RHS aero path actually
        # consults: effector_sampling.jl samples density through
        # _density_model_for_sat(p, sat_idx), which reads this vector, whereas
        # _gram_isolated_pool_batch_eval! lives in the density *callback's*
        # batched branch that this workload never enters.
        is_native_gram && SimulationModel.SimulationCallbacks._warm_gram_pool_model!(instance, density_model)
        push!(instances, instance)
    end
    return nothing
end

# Called once per run, immediately before the solve and after every pre-solve
# probe (RHS calibration sweep, contention probe, callback width calibration,
# per-satellite instance warm-up). Those probes query the run's density models,
# and on a native GRAM model with perturbed winds each query advances a random
# walk; how many they issue depends on the calibration store, the thread count
# and whether an earlier run already cached a verdict. Resetting here makes the
# solve's perturbed winds start from the configured seed whatever ran before.
#
# Only a run whose query history reaches the dynamics is reset (winds on and a
# history-dependent model, `_run_density_history_dependent`); for every other
# run this is a no-op, because reseeding buys it nothing and costs the warm-up
# below.
#
# Reseeding native Earth-GRAM (`setSeed`) marks the atmosphere as not yet
# initialized, so its next update re-runs the one-time initialization branch
# that reaches CSPICE -- the branch whose concurrent execution across instances
# aborts the process with SPICE(BADSUBSCRIPT), and which
# `_warm_gram_pool_model!` exists to take serially. Every reseeded native model
# (the configured one, each per-satellite instance and each isolated-pool
# model) is therefore warmed again right here, on this task, under the
# process-wide GRAM lock, before the solve can touch it from a worker thread.
# Pool and per-satellite instances were built as "fresh copy + that same warm
# query", so a reseeded and re-warmed instance is again exactly that.
#
# The GRAM track caches and look-ahead caches hold values sampled before the
# reset (e.g. by a calibration probe at t0); they are cleared so the solve's
# first samples come from the reseeded walk.
function _reset_density_model_histories!(p)::Nothing
    CB = SimulationModel.SimulationCallbacks
    CB._run_density_history_dependent(p.args) || return nothing
    _reset_and_rewarm_density_model!(p.args.environment_model.density_model)
    for model in p.shared_buffers.density_models
        _reset_and_rewarm_density_model!(model)
    end
    for model in p.shared_buffers.gram_isolated_pool_models
        _reset_and_rewarm_density_model!(model)
    end
    fill!(p.shared_buffers.gram_density_cache, nothing)
    fill!(p.shared_buffers.vacuum_gram_caches, nothing)
    return nothing
end

# Reseed one model if its history matters, then drive its one-time native
# initialization serially. Returns whether it was reseeded.
function _reset_and_rewarm_density_model!(model)::Bool
    EM = SimulationModel.EnvironmentModels
    EM.density_model_history_dependent(model) || return false
    Base.invokelatest(EM.reset_density_model_history!, model)::Bool || return false
    native = model isa EM.GRAMAtmosphereModelSurrogate ? model.base_model : model
    if native isa EM.GRAMAtmosphereModel
        SimulationModel.SimulationCallbacks._rewarm_reseeded_gram_model!(native)
    end
    return true
end

# Use the same geometric convention at startup and when reconciling undelivered
# crossings. At the boundary (within the existing roundoff band), outward
# motion is outside; inward or tangential motion is inside.
@inline function _inside_atmosphere_at_state(u, i::Int, boundary)
    position = _state_position_ii(u, i)
    height = norm(position) - boundary
    if abs(height) <= 64 * eps(boundary)
        return dot(position, _state_velocity_ii(u, i)) <= 0.0
    end
    return height < 0.0
end

# in_atmosphere[] otherwise defaults to false for every satellite (runtime_types.jl)
# and is only ever flipped by the up/down-crossing event callback in
# event_callbacks.jl. A satellite whose initial orbit never crosses EI --
# because it starts (and stays) below it, e.g. a circular low-altitude orbit --
# would then incorrectly read as "not in atmosphere" for the entire mission,
# silently skipping the vacuum-predicted GRAM cache and the finer
# dt_max_atmosphere step size. Set the flag from the starting position and
# boundary direction using the crossing convention,
# instead of leaving every satellite to default to the "above the atmosphere"
# state regardless of where it actually starts.
function _initialize_in_atmosphere_flags!(p, initial_conditions)::Nothing
    n = length(p.is_active)
    length(p.shared_buffers.in_atmosphere) == n || resize!(p.shared_buffers.in_atmosphere, n)
    boundary = p.args.environment_model.planet.Rp_e + p.args.environment_model.EI * 1e3
    @inbounds for i in 1:n
        p.shared_buffers.in_atmosphere[i] = _inside_atmosphere_at_state(initial_conditions, i, boundary)
    end
    return nothing
end

Base.@nospecializeinfer function _initialize_density_cache_buffers!(p)
    @nospecialize
    n_sats = length(p.args.dynamics_model.spacecraft)
    caches = p.shared_buffers.gram_density_cache
    if length(caches) != n_sats
        resize!(caches, n_sats)
    end
    fill!(caches, nothing)
    return nothing
end

Base.@nospecializeinfer function _initialize_gram_isolated_pool_buffers!(p)
    @nospecialize
    empty!(p.shared_buffers.gram_isolated_pool_models)
    empty!(p.shared_buffers.gram_isolated_pool_locks)
    empty!(p.shared_buffers.gram_route_trials)
    p.shared_buffers.gram_batches_seen[] = 0
    p.shared_buffers.gram_process_ask_at[] = 0
    p.shared_buffers.gram_pool_build_s[] = NaN
    p.shared_buffers.gram_serial_batch_s[] = Inf
    p.shared_buffers.gram_step_pending[] = nothing
    return nothing
end

Base.@nospecializeinfer function _initialize_harmonics_workspace_buffers!(p)
    @nospecialize
    n_sats = length(p.args.dynamics_model.spacecraft)
    workspaces = p.shared_buffers.harmonics_workspaces
    if length(workspaces) != n_sats
        resize!(workspaces, n_sats)
    end
    fill!(workspaces, nothing)
    scratch = p.shared_buffers.rhs_force_scratch
    length(scratch) == 2 * n_sats ||
        (resize!(scratch, 2 * n_sats); scratch .= [zero(MVector{3, Float64}) for _ in 1:(2 * n_sats)])
    return nothing
end

Base.@nospecializeinfer function _initialize_nbody_workspace_buffers!(p)
    @nospecialize
    n_sats = length(p.args.dynamics_model.spacecraft)
    workspaces = p.shared_buffers.nbody_workspaces
    if length(workspaces) != n_sats
        resize!(workspaces, n_sats)
    end
    fill!(workspaces, nothing)
    return nothing
end

Base.@nospecializeinfer function _initialize_aero_workspace_buffers!(p)
    @nospecialize
    n_sats = length(p.args.dynamics_model.spacecraft)
    workspaces = p.shared_buffers.aero_workspaces
    if length(workspaces) != n_sats
        resize!(workspaces, n_sats)
    end
    fill!(workspaces, nothing)
    return nothing
end

Base.@nospecializeinfer function _initialize_srp_sun_cache_buffer!(p)
    @nospecialize
    p.shared_buffers.srp_sun_ephemeris_cache[] = nothing
    return nothing
end

Base.@nospecializeinfer function _initialize_nbody_ephemeris_cache_buffer!(p)
    @nospecialize
    p.shared_buffers.nbody_ephemeris_cache[] = nothing
    return nothing
end

Base.@nospecializeinfer function _initialize_planet_frame_cache_buffer!(p)
    @nospecialize
    p.shared_buffers.planet_frame_ephemeris_cache[] = nothing
    return nothing
end

Base.@nospecializeinfer function _initialize_spice_rhs_memo_mode!(p)
    @nospecialize
    p.shared_buffers.spice_rhs_memo_enabled[] = _spice_rhs_memo_enabled()
    return nothing
end

@inline function _reset_spice_runtime_counters!(p)
    counters = p.shared_buffers.spice_runtime_counters
    Base.Threads.atomic_xchg!(counters.nbody_spkpos_runtime_calls, 0)
    Base.Threads.atomic_xchg!(counters.nbody_spkpos_cache_build_calls, 0)
    Base.Threads.atomic_xchg!(counters.srp_spkpos_runtime_calls, 0)
    Base.Threads.atomic_xchg!(counters.srp_spkpos_cache_build_calls, 0)
    Base.Threads.atomic_xchg!(counters.planet_pxform_runtime_calls, 0)
    Base.Threads.atomic_xchg!(counters.planet_pxform_cache_build_calls, 0)
    return nothing
end

# SPICE calls that bypass the ephemeris tables, counted process-wide: the
# tables answer the RHS, and anything that reaches spkpos, pxform or sxform
# directly (a callback, a guidance query, a table-miss fallback) is counted here.
_direct_spice_call_counts() = (;
    SimulationModel.EphemeridesModels.direct_spice_call_counts()...,
    sxform=SimulationModel.FrameTransforms._DIRECT_SXFORM_CALLS[],
)

function _reset_direct_spice_call_counts!()
    SimulationModel.EphemeridesModels.reset_direct_spice_call_counts!()
    Base.Threads.atomic_xchg!(SimulationModel.FrameTransforms._DIRECT_SXFORM_CALLS, 0)
    return nothing
end

@inline function _reset_spice_rhs_memo!(p)
    memo = p.shared_buffers.spice_rhs_memo
    lock(memo.lock) do
        memo.et = NaN
        memo.primary_body_name = ""
        empty!(memo.body_positions_j2000_m)
    end
    return nothing
end

@inline function _spice_runtime_counters_snapshot(p)
    counters = p.shared_buffers.spice_runtime_counters
    nbody_runtime = counters.nbody_spkpos_runtime_calls[]
    nbody_build = counters.nbody_spkpos_cache_build_calls[]
    srp_runtime = counters.srp_spkpos_runtime_calls[]
    srp_build = counters.srp_spkpos_cache_build_calls[]
    planet_runtime = counters.planet_pxform_runtime_calls[]
    planet_build = counters.planet_pxform_cache_build_calls[]
    direct = _direct_spice_call_counts()
    return (
        direct_spkpos_calls=direct.spkpos,
        direct_pxform_calls=direct.pxform,
        direct_sxform_calls=direct.sxform,
        nbody_spkpos_runtime_calls=nbody_runtime,
        nbody_spkpos_cache_build_calls=nbody_build,
        nbody_spkpos_total_calls=(nbody_runtime + nbody_build),
        srp_spkpos_runtime_calls=srp_runtime,
        srp_spkpos_cache_build_calls=srp_build,
        srp_spkpos_total_calls=(srp_runtime + srp_build),
        planet_pxform_runtime_calls=planet_runtime,
        planet_pxform_cache_build_calls=planet_build,
        planet_pxform_total_calls=(planet_runtime + planet_build)
    )
end

# An effector needs third-body ephemerides either as an N-body gravity model or
# by declaring environment_requirements(model).third_body_names (the public
# extension hook), which the effector sampler serves for any model.
@inline function _has_active_nbody_effector(dynamic_effectors::Tuple)::Bool
    @inbounds for effector in dynamic_effectors
        if _is_nbody_effector_like(effector) && !isempty(effector.body_names)
            return true
        end
        isempty(SimulationModel.environment_requirements(effector).third_body_names) || return true
    end
    return false
end

function _collect_nbody_query_names(dynamic_effectors::Tuple)::Vector{String}
    names = String[]
    seen = Set{String}()
    @inbounds for effector in dynamic_effectors
        declared = SimulationModel.environment_requirements(effector).third_body_names
        sources = _is_nbody_effector_like(effector) ? (effector.body_names, declared) : (declared,)
        for body_names in sources, body_name in body_names
            query_name = SimulationModel.DynamicEffectors._spice_query_name(body_name)
            if !(query_name in seen)
                push!(names, query_name)
                push!(seen, query_name)
            end
        end
    end
    return names
end

# The run's start in the ephemerides model's seconds past J2000: its epoch hook,
# and otherwise the built-in conversion for a model whose type has a built-in
# model's name.
@inline function _ephemerides_time_seconds_flexible(initial_time, ephemerides_model)::Float64
    if hasmethod(SimulationModel.ephemerides_epoch_seconds, Tuple{typeof(ephemerides_model), typeof(initial_time)})
        return SimulationModel.EphemeridesModels.ephemerides_epoch_seconds(ephemerides_model, initial_time)
    end

    model_name = nameof(typeof(ephemerides_model))
    if model_name == :SpiceEphemeridesModel
        utc = SimulationModel.EphemeridesModels._initial_time_utc_string(initial_time)
        return lock(RuntimeServices.SPICE_LOCK) do
            utc2et(utc)
        end
    elseif model_name == :SimpleEphemeridesModel
        start_time = SimulationModel.EphemeridesModels._initial_time_datetime(initial_time)
        elapsed_ms = Dates.value(start_time - SimulationModel.EphemeridesModels._J2000_UTC)
        return Float64(ephemerides_model.reference_epoch_seconds) + elapsed_ms / 1000.0
    end

    throw(MethodError(SimulationModel.ephemerides_epoch_seconds, (ephemerides_model, initial_time)))
end

# The tables' grid is `et_start + k * dt_s`, uniform, and a function of the start
# epoch and spacing alone; only its length depends on `mission_end_s`. The two
# samples past the last whole step give a query at any time up to the mission end
# the same four-sample window it gets in a run of any greater length. A run that
# stops at a checkpoint and one that resumes from it, or a straight run, then read
# the same table values at every time they share, so their results are bit-identical.
# The grid reaches at most `2 * dt_s` past the mission end.
@inline function _nbody_ephemeris_cache_sample_count(mission_end_s::Float64, dt_s::Float64)::Int
    return Int(ceil(mission_end_s / dt_s)) + 3
end

function _nbody_ephemeris_body_index_by_name(body_query_names::Vector{String})::Dict{String, Int}
    body_index_by_name = Dict{String, Int}()
    @inbounds for (idx, body_name) in pairs(body_query_names)
        body_index_by_name[body_name] = idx
    end
    return body_index_by_name
end

function _nbody_ephemeris_cache_from_samples(
    primary_body_name::String,
    body_query_names::Vector{String},
    ets::Vector{Float64},
    positions_j2000_m::Matrix{SVector{3, Float64}}
)::SimulationModel.NBodyEphemerisCache
    body_index_by_name = _nbody_ephemeris_body_index_by_name(body_query_names)
    return SimulationModel.NBodyEphemerisCache(
        primary_body_name,
        body_query_names,
        body_index_by_name,
        ets,
        positions_j2000_m
    )
end

@inline function _increment_atomic_counter!(counter)
    counter === nothing && return nothing
    Base.Threads.atomic_add!(counter, 1)
    return nothing
end

function _build_nbody_ephemeris_cache(
    primary_body_name::String,
    body_query_names::Vector{String},
    et_start::Float64,
    mission_end_s::Float64,
    dt_s::Float64;
    counter=nothing
)::SimulationModel.NBodyEphemerisCache
    n_samples = _nbody_ephemeris_cache_sample_count(mission_end_s, dt_s)
    n_bodies = length(body_query_names)
    ets = Vector{Float64}(undef, n_samples)
    positions = Matrix{SVector{3, Float64}}(undef, n_samples, n_bodies)

    lock(RuntimeServices.SPICE_LOCK) do
        @inbounds for sample_idx in 1:n_samples
            et = et_start + (sample_idx - 1) * dt_s
            ets[sample_idx] = et
            for body_idx in 1:n_bodies
                body_query = body_query_names[body_idx]
                positions[sample_idx, body_idx] = SimulationModel.EphemeridesModels._spice_position_j2000_m_unlocked(body_query, et, primary_body_name)
                _increment_atomic_counter!(counter)
            end
        end
    end

    return _nbody_ephemeris_cache_from_samples(primary_body_name, copy(body_query_names), ets, positions)
end

@inline function _prewarmed_nbody_ephemeris_lookup(primary_body_name::String, body_query_names::Vector{String}, et_start::Float64, mission_end_s::Float64, dt_s::Float64)
    reuse_key = _nbody_ephemeris_reuse_key(primary_body_name, body_query_names, et_start, mission_end_s, dt_s)
    return _ephemeris_reuse_lookup(_NBODY_EPHEMERIS_PREWARMED_CACHE, reuse_key)
end

@inline function _register_prewarmed_nbody_ephemeris_cache!(
    primary_body_name::String,
    body_query_names::Vector{String},
    et_start::Float64,
    mission_end_s::Float64,
    dt_s::Float64,
    cache::SimulationModel.NBodyEphemerisCache;
    replace::Bool=false
)::SimulationModel.NBodyEphemerisCache
    reuse_key = _nbody_ephemeris_reuse_key(primary_body_name, body_query_names, et_start, mission_end_s, dt_s)
    return _ephemeris_explicit_cache_store!(_NBODY_EPHEMERIS_PREWARMED_CACHE, reuse_key, cache; replace=replace)
end

function _nbody_ephemeris_cache_payload(
    cache::SimulationModel.NBodyEphemerisCache,
    et_start::Float64,
    mission_end_s::Float64,
    dt_s::Float64
)
    return (
        schema_version=NBODY_EPHEMERIS_CACHE_SCHEMA_VERSION,
        created_utc=string(now(UTC)),
        primary_body_name=cache.primary_body_name,
        body_query_names=copy(cache.body_query_names),
        et_start=Float64(et_start),
        mission_end_s=Float64(mission_end_s),
        dt_s=Float64(dt_s),
        ets=copy(cache.ets),
        positions_j2000_m=copy(cache.positions_j2000_m),
    )
end

function _write_nbody_ephemeris_cache_file!(
    path::String,
    cache::SimulationModel.NBodyEphemerisCache,
    et_start::Float64,
    mission_end_s::Float64,
    dt_s::Float64
)::String
    payload = _nbody_ephemeris_cache_payload(cache, et_start, mission_end_s, dt_s)
    _atomic_write_file(path, tmp -> open(tmp, "w") do io
        serialize(io, payload)
    end)
    return path
end

@inline function _payload_field(payload, field::Symbol)
    hasproperty(payload, field) || throw(ArgumentError("N-body ephemeris cache payload missing required field $(repr(field))."))
    return getproperty(payload, field)
end

function _cache_from_nbody_ephemeris_payload(payload)
    payload isa NamedTuple || throw(ArgumentError("N-body ephemeris cache payload must be a NamedTuple serialized by SpaceAGORA."))

    schema_version = String(_payload_field(payload, :schema_version))
    schema_version == NBODY_EPHEMERIS_CACHE_SCHEMA_VERSION || throw(ArgumentError(
        "Unsupported N-body ephemeris cache schema_version=$(repr(schema_version)); expected $(repr(NBODY_EPHEMERIS_CACHE_SCHEMA_VERSION))."
    ))

    primary_body_name = String(_payload_field(payload, :primary_body_name))
    body_query_names = String[String(name) for name in _payload_field(payload, :body_query_names)]
    et_start = Float64(_payload_field(payload, :et_start))
    mission_end_s = Float64(_payload_field(payload, :mission_end_s))
    dt_s = Float64(_payload_field(payload, :dt_s))
    ets = Vector{Float64}(_payload_field(payload, :ets))
    positions_j2000_m = Matrix{SVector{3, Float64}}(_payload_field(payload, :positions_j2000_m))

    isfinite(et_start) || throw(ArgumentError("Serialized N-body ephemeris cache et_start must be finite."))
    (isfinite(mission_end_s) && mission_end_s > 0.0) || throw(ArgumentError("Serialized N-body ephemeris cache mission_end_s must be > 0."))
    (isfinite(dt_s) && dt_s > 0.0) || throw(ArgumentError("Serialized N-body ephemeris cache dt_s must be > 0."))
    isempty(body_query_names) && throw(ArgumentError("Serialized N-body ephemeris cache must include at least one body_query_name."))
    length(ets) >= 2 || throw(ArgumentError("Serialized N-body ephemeris cache must include at least two samples."))
    size(positions_j2000_m, 1) == length(ets) || throw(ArgumentError("Serialized N-body ephemeris cache positions sample count does not match ets length."))
    size(positions_j2000_m, 2) == length(body_query_names) || throw(ArgumentError("Serialized N-body ephemeris cache body count does not match body_query_names length."))

    cache = _nbody_ephemeris_cache_from_samples(primary_body_name, body_query_names, ets, positions_j2000_m)
    return (
        cache=cache,
        et_start=et_start,
        mission_end_s=mission_end_s,
        dt_s=dt_s,
    )
end

function _load_nbody_ephemeris_cache!(path::String; replace::Bool=true)::SimulationModel.NBodyEphemerisCache
    payload = open(path, "r") do io
        deserialize(io)
    end
    loaded = _cache_from_nbody_ephemeris_payload(payload)
    cache = _register_prewarmed_nbody_ephemeris_cache!(
        loaded.cache.primary_body_name,
        loaded.cache.body_query_names,
        loaded.et_start,
        loaded.mission_end_s,
        loaded.dt_s,
        loaded.cache;
        replace=replace
    )
    return cache
end

function _prewarm_nbody_ephemeris_cache(
    args;
    dt_s::Union{Nothing, Real}=nothing,
    mission_end_s::Union{Nothing, Real}=nothing,
    save_path::Union{Nothing, AbstractString}=nothing
)::SimulationModel.NBodyEphemerisCache
    _validate_ephemerides_support!(args)
    _has_active_nbody_effector(args.dynamics_model.dynamic_effectors) || throw(ArgumentError(
        "prewarm_nbody_ephemeris_cache requires at least one active NBodyGravityModel with non-empty body_names " *
        "or a model declaring environment_requirements(model).third_body_names."
    ))

    resolved_dt_s = isnothing(dt_s) ? _nbody_ephemeris_cache_dt_s() : Float64(dt_s)
    (isfinite(resolved_dt_s) && resolved_dt_s > 0.0) || throw(ArgumentError("dt_s must be > 0.0, got $(repr(dt_s))."))
    resolved_mission_end_s = isnothing(mission_end_s) ? args.mission_configuration.mission_time : Float64(mission_end_s)
    (isfinite(resolved_mission_end_s) && resolved_mission_end_s > 0.0) || throw(ArgumentError("mission_end_s must be > 0.0, got $(repr(mission_end_s))."))

    n_samples = _nbody_ephemeris_cache_sample_count(resolved_mission_end_s, resolved_dt_s)
    max_samples = _nbody_ephemeris_cache_max_samples()
    if n_samples > max_samples
        throw(ArgumentError(
            "N-body ephemeris prewarm requires samples=$n_samples, which exceeds SPACEAGORA_NBODY_EPHEMERIS_CACHE_MAX_SAMPLES=$max_samples. " *
            "Increase the max-samples policy or choose a larger dt_s / shorter mission_end_s."
        ))
    end

    body_query_names = _collect_nbody_query_names(args.dynamics_model.dynamic_effectors)
    isempty(body_query_names) && throw(ArgumentError(
        "prewarm_nbody_ephemeris_cache requires at least one third body to cache."
    ))

    ephemerides_model = args.environment_model.ephemerides_model
    et_start = _ephemerides_time_seconds_flexible(args.initial_time, ephemerides_model)
    primary_body_name = SimulationModel.DynamicEffectors._spice_query_name(args.environment_model.planet.name)

    cache = _prewarmed_nbody_ephemeris_lookup(primary_body_name, body_query_names, et_start, resolved_mission_end_s, resolved_dt_s)
    if !(cache isa SimulationModel.NBodyEphemerisCache)
        reused = _ephemeris_reuse_lookup(
            _NBODY_EPHEMERIS_REUSE_CACHE,
            _nbody_ephemeris_reuse_key(primary_body_name, body_query_names, et_start, resolved_mission_end_s, resolved_dt_s)
        )
        if reused isa SimulationModel.NBodyEphemerisCache
            cache = _register_prewarmed_nbody_ephemeris_cache!(
                primary_body_name,
                body_query_names,
                et_start,
                resolved_mission_end_s,
                resolved_dt_s,
                reused
            )
        else
            cache = _build_nbody_ephemeris_cache(primary_body_name, body_query_names, et_start, resolved_mission_end_s, resolved_dt_s)
            cache = _register_prewarmed_nbody_ephemeris_cache!(
                primary_body_name,
                body_query_names,
                et_start,
                resolved_mission_end_s,
                resolved_dt_s,
                cache
            )
        end
    end

    if save_path !== nothing
        path_str = String(save_path)
        isempty(strip(path_str)) && throw(ArgumentError("save_path must not be empty when provided."))
        _write_nbody_ephemeris_cache_file!(path_str, cache, et_start, resolved_mission_end_s, resolved_dt_s)
    end
    return cache
end

Base.@nospecializeinfer function _initialize_srp_sun_ephemeris_cache!(p, et_start::Float64, mission_end_s::Float64)
    @nospecialize
    _srp_ephemeris_cache_enabled() || return nothing
    _has_active_srp_effector(p.args.dynamics_model.dynamic_effectors) || return nothing
    if !isfinite(mission_end_s) || mission_end_s <= 0.0
        return nothing
    end

    dt_s = _srp_ephemeris_cache_dt_s()
    n_samples = _nbody_ephemeris_cache_sample_count(mission_end_s, dt_s)
    max_samples = _srp_ephemeris_cache_max_samples()
    if n_samples > max_samples
        @warn "SRP ephemeris cache disabled: required samples=$n_samples exceeds SPACEAGORA_SRP_EPHEMERIS_CACHE_MAX_SAMPLES=$max_samples."
        return nothing
    end

    primary_body_name = SimulationModel.DynamicEffectors._spice_query_name(p.args.environment_model.planet.name)
    if _ephemeris_reuse_enabled()
        reuse_key = _srp_ephemeris_reuse_key(primary_body_name, et_start, mission_end_s, dt_s)
        reused = _ephemeris_reuse_lookup(_SRP_EPHEMERIS_REUSE_CACHE, reuse_key)
        if reused isa SimulationModel.SRPSunEphemerisCache
            p.shared_buffers.srp_sun_ephemeris_cache[] = reused
            return nothing
        end
    end
    ets = Vector{Float64}(undef, n_samples)
    positions = Vector{SVector{3, Float64}}(undef, n_samples)

    lock(RuntimeServices.SPICE_LOCK) do
        @inbounds for sample_idx in 1:n_samples
            et = et_start + (sample_idx - 1) * dt_s
            ets[sample_idx] = et
            positions[sample_idx] = SimulationModel.EphemeridesModels._spice_position_j2000_m_unlocked("sun", et, primary_body_name)
            Base.Threads.atomic_add!(p.shared_buffers.spice_runtime_counters.srp_spkpos_cache_build_calls, 1)
        end
    end

    cache_value = SimulationModel.SRPSunEphemerisCache(ets, positions)
    if _ephemeris_reuse_enabled()
        reuse_key = _srp_ephemeris_reuse_key(primary_body_name, et_start, mission_end_s, dt_s)
        cache_value = _ephemeris_reuse_store!(_SRP_EPHEMERIS_REUSE_CACHE, reuse_key, cache_value, _ephemeris_reuse_max_entries())
    end
    p.shared_buffers.srp_sun_ephemeris_cache[] = cache_value
    if p.args.simulation_settings.verbose
        println(
            "Initialized SRP Sun ephemeris cache: samples=$(n_samples), dt=$(round(dt_s; digits=3)) s, span=$(round(mission_end_s; digits=3)) s."
        )
    end
    return nothing
end

Base.@nospecializeinfer function _initialize_nbody_ephemeris_cache!(p, et_start::Float64, mission_end_s::Float64)
    @nospecialize
    _nbody_ephemeris_cache_enabled() || return nothing
    _has_active_nbody_effector(p.args.dynamics_model.dynamic_effectors) || return nothing
    if !isfinite(mission_end_s) || mission_end_s <= 0.0
        return nothing
    end

    body_query_names = _collect_nbody_query_names(p.args.dynamics_model.dynamic_effectors)
    isempty(body_query_names) && return nothing

    dt_s = _nbody_ephemeris_cache_dt_s()
    n_samples = _nbody_ephemeris_cache_sample_count(mission_end_s, dt_s)
    max_samples = _nbody_ephemeris_cache_max_samples()
    if n_samples > max_samples
        @warn "N-body ephemeris cache disabled: required samples=$n_samples exceeds SPACEAGORA_NBODY_EPHEMERIS_CACHE_MAX_SAMPLES=$max_samples."
        return nothing
    end

    primary_body_name = SimulationModel.DynamicEffectors._spice_query_name(p.args.environment_model.planet.name)
    prewarmed = _prewarmed_nbody_ephemeris_lookup(primary_body_name, body_query_names, et_start, mission_end_s, dt_s)
    if prewarmed isa SimulationModel.NBodyEphemerisCache
        p.shared_buffers.nbody_ephemeris_cache[] = prewarmed
        return nothing
    end
    if _ephemeris_reuse_enabled()
        reuse_key = _nbody_ephemeris_reuse_key(primary_body_name, body_query_names, et_start, mission_end_s, dt_s)
        reused = _ephemeris_reuse_lookup(_NBODY_EPHEMERIS_REUSE_CACHE, reuse_key)
        if reused isa SimulationModel.NBodyEphemerisCache
            p.shared_buffers.nbody_ephemeris_cache[] = reused
            return nothing
        end
    end
    n_bodies = length(body_query_names)
    cache_value = _build_nbody_ephemeris_cache(
        primary_body_name,
        body_query_names,
        et_start,
        mission_end_s,
        dt_s;
        counter=p.shared_buffers.spice_runtime_counters.nbody_spkpos_cache_build_calls
    )
    if _ephemeris_reuse_enabled()
        reuse_key = _nbody_ephemeris_reuse_key(primary_body_name, body_query_names, et_start, mission_end_s, dt_s)
        cache_value = _ephemeris_reuse_store!(_NBODY_EPHEMERIS_REUSE_CACHE, reuse_key, cache_value, _ephemeris_reuse_max_entries())
    end
    p.shared_buffers.nbody_ephemeris_cache[] = cache_value
    if p.args.simulation_settings.verbose
        println(
            "Initialized N-body ephemeris cache: bodies=$(n_bodies), samples=$(n_samples), dt=$(round(dt_s; digits=3)) s, span=$(round(mission_end_s; digits=3)) s."
        )
    end
    return nothing
end

Base.@nospecializeinfer function _initialize_planet_frame_ephemeris_cache!(p, et_start::Float64, mission_end_s::Float64)
    @nospecialize
    _planet_frame_cache_enabled() || return nothing
    if !isfinite(mission_end_s) || mission_end_s <= 0.0
        return nothing
    end

    dt_s = _planet_frame_cache_dt_s()
    n_samples = _nbody_ephemeris_cache_sample_count(mission_end_s, dt_s)
    max_samples = _planet_frame_cache_max_samples()
    if n_samples > max_samples
        @warn "Planet frame cache disabled: required samples=$n_samples exceeds SPACEAGORA_PLANET_FRAME_CACHE_MAX_SAMPLES=$max_samples."
        return nothing
    end

    planet = p.args.environment_model.planet
    ephemerides_model = p.args.environment_model.ephemerides_model
    if _ephemeris_reuse_enabled()
        reuse_key = _planet_frame_ephemeris_reuse_key(planet, ephemerides_model, et_start, mission_end_s, dt_s)
        reused = _ephemeris_reuse_lookup(_PLANET_FRAME_EPHEMERIS_REUSE_CACHE, reuse_key)
        if reused isa SimulationModel.PlanetFrameEphemerisCache
            p.shared_buffers.planet_frame_ephemeris_cache[] = reused
            return nothing
        end
    end
    ets = Vector{Float64}(undef, n_samples)
    quaternions = Vector{SVector{4, Float64}}(undef, n_samples)

    @inbounds for sample_idx in 1:n_samples
        et = et_start + (sample_idx - 1) * dt_s
        ets[sample_idx] = et
        l_pi = SimulationModel.EphemeridesModels.ephemerides_frame_lpi(ephemerides_model, planet, et)
        quaternions[sample_idx] = SimulationModel.dcm_to_quaternion(l_pi)
        if SimulationModel.ephemerides_requires_spice(ephemerides_model)
            Base.Threads.atomic_add!(p.shared_buffers.spice_runtime_counters.planet_pxform_cache_build_calls, 1)
        end
    end

    cache_value = SimulationModel.PlanetFrameEphemerisCache(ets, quaternions)
    if _ephemeris_reuse_enabled()
        reuse_key = _planet_frame_ephemeris_reuse_key(planet, ephemerides_model, et_start, mission_end_s, dt_s)
        cache_value = _ephemeris_reuse_store!(_PLANET_FRAME_EPHEMERIS_REUSE_CACHE, reuse_key, cache_value, _ephemeris_reuse_max_entries())
    end
    p.shared_buffers.planet_frame_ephemeris_cache[] = cache_value
    if p.args.simulation_settings.verbose
        println(
            "Initialized planet frame cache: samples=$(n_samples), dt=$(round(dt_s; digits=3)) s, span=$(round(mission_end_s; digits=3)) s."
        )
    end
    return nothing
end

# ---------------------------------------------------------------------------
# Articulated spacecraft (any non-fixed `Joint`)
# ---------------------------------------------------------------------------
#
# A spacecraft is articulated if and only if at least one of its joints is not `:fixed`.
# Everything below is skipped for every other spacecraft, so rigid runs are unchanged.

@inline _spacecraft_articulated(sc)::Bool = SimulationModel.articulated_has_moving_joints(sc)

@inline function _any_articulated_spacecraft(args)::Bool
    @inbounds for sc in args.dynamics_model.spacecraft
        _spacecraft_articulated(sc) && return true
    end
    return false
end

# Whether the dynamics evaluate per-link models through `link_wrench` on every
# spacecraft of the run, as `_initialize_articulated_runtimes!` switches it on.
_per_link_kernel_run(args)::Bool =
    args.simulation_settings.articulated_live_pose_loads && _any_articulated_spacecraft(args)

# Link indices an effector drives kinematically (`controlled_panel_links`), looking one level into
# its fields (the energy-depletion controller holds its panel effector as a field).
function _effector_controlled_panel_links(effector)::Vector{Int}
    out = Int[]
    _collect_controlled_panel_links!(out, effector, 0)
    return out
end

function _collect_controlled_panel_links!(out::Vector{Int}, effector, depth::Int)
    if hasproperty(effector, :controlled_panel_links)
        append!(out, Int.(collect(getproperty(effector, :controlled_panel_links))))
    end
    depth >= 1 && return nothing
    isstructtype(typeof(effector)) || return nothing
    for name in propertynames(effector)
        value = getproperty(effector, name)
        (value isa Number || value isa AbstractString || value isa Symbol || value isa AbstractArray ||
            value isa Tuple || value === nothing) && continue
        isstructtype(typeof(value)) || continue
        _collect_controlled_panel_links!(out, value, depth + 1)
    end
    return nothing
end

function _all_gnc_effectors(args)
    return Iterators.flatten((
        args.guidance_model.guidance_effectors,
        args.control_model.control_effectors,
        args.dynamics_model.dynamic_effectors,
    ))
end

Base.@nospecializeinfer function _validate_interlinks!(args, solver_mode::Symbol)
    @nospecialize
    model = args.interlink_model
    model === nothing && return nothing
    for link in model.graph.edge_properties
        hasmethod(SimulationModel.link_range_m, Tuple{typeof(link)}) || throw(ArgumentError(
            "The interlink kind $(nameof(typeof(link))) has no link_range_m method; implement " *
            "SpaceAGORA.link_range_m(::$(nameof(typeof(link)))), the maximum range in metres."))
        # A link that turns its endpoints, or points its terminals, needs their attitude.
        SimulationModel.link_applies_torque(link) && !args.mission_configuration.orientation_sim && throw(ArgumentError(
            "This $(nameof(typeof(link))) applies torques to its endpoints (link_applies_torque), which needs " *
            "attitude: set orientation_sim=true, or use options without torques."))
        SimulationModel.InterLinkModels._link_needs_attitude(link) && !args.mission_configuration.orientation_sim &&
            throw(ArgumentError("This $(nameof(typeof(link))) reads its endpoints' attitude (its pointing), which " *
                "needs orientation_sim=true."))
    end
    SimulationModel.SchedulingPolicies._check_candidate_score(args.scheduling_policy_model.objective)
    # Only a weighted policy has terms for the history to record.
    model.record_terms && !(args.scheduling_policy_model.objective isa SimulationModel.SchedulingPolicies.WeightedPolicy) &&
        throw(ArgumentError("InterlinkModel(record_terms=true) records the terms of a WeightedPolicy; this run's " *
            "scheduling policy is a $(nameof(typeof(args.scheduling_policy_model.objective))), which has none."))
    # A checkpointed run's policy must be one its checkpoints can record.
    _typed_checkpoint_enabled(args) && _scheduling_policy_entry(args.scheduling_policy_model.objective)
    solver_mode in (:gravity_backbone_split, :split_imex, :multirate) &&
        throw(ArgumentError("Interlinks require a full-state solver such as :tsit5; $solver_mode is not supported."))
    spacecraft = args.dynamics_model.spacecraft
    external_owned = _external_owned_indices(args)
    for (satellite, terminal) in model.graph.vertices
        if satellite < 0
            stations = model.ground_stations
            -satellite <= length(stations) || throw(ArgumentError(
                "Interlink graph references ground station $(-satellite), but the interlink model has $(length(stations))."))
            1 <= terminal <= length(stations[-satellite].antennas) ||
                throw(ArgumentError("Invalid interlink antenna $terminal on ground station $(-satellite)."))
            continue
        end
        1 <= satellite <= length(spacecraft) ||
            throw(ArgumentError("Interlink graph references spacecraft index $satellite, but the configuration has $(length(spacecraft)) spacecraft."))
        sc = spacecraft[satellite]
        1 <= terminal <= SimulationModel.terminal_count(sc) ||
            throw(ArgumentError("Invalid interlink terminal $terminal on spacecraft $satellite."))
        satellite in external_owned && throw(ArgumentError(
            "Interlinks cannot act on externally propagated spacecraft $satellite; force exchange with the external propagator is not implemented."))
        (_spacecraft_articulated(sc) || _spacecraft_has_attachments(sc) ||
            _robot_arm_coupling(args, satellite, 0.0) !== nothing) && throw(ArgumentError(
            "Interlinks currently apply a net translational force to rigid spacecraft; articulated or compliant spacecraft $satellite is not supported."))
    end
    _prepare_interlink_terminals!(args)
    return nothing
end

# Onboard data parts: a spacecraft with a data source needs a data store to put
# its data in, and each source kind needs a production rate.
Base.@nospecializeinfer function _validate_data_parts!(args)
    @nospecialize
    for (i, sc) in enumerate(args.dynamics_model.spacecraft)
        sc isa SimulationModel.SpacecraftModel || continue
        for link in sc.links, source in link.data_sources
            SimulationModel.has_data_store(sc) || throw(ArgumentError(
                "Spacecraft $i has a data source but no data store to hold its data; mount one with " *
                "add_data!(spacecraft, spacecraft.root, DataStore(capacity_bits=...))."))
            hasmethod(SimulationModel.data_production_bps,
                Tuple{typeof(source), SimulationModel.StateSample, SimulationModel.LinkContext, Float64}) || throw(ArgumentError(
                "The data source kind $(nameof(typeof(source))) has no data_production_bps method; implement " *
                "SpaceAGORA.data_production_bps(source::$(nameof(typeof(source))), x, ctx, t), its production rate in bit/s."))
        end
    end
    return nothing
end

# Terminal hardware endpoints: record them on the model; a spacecraft whose
# link-driven terminals a mounted-actuation controller also holds levels for is
# told once that the link drives them (the controller's levels for them apply
# nothing).
Base.@nospecializeinfer function _prepare_interlink_terminals!(args)
    @nospecialize
    model = args.interlink_model
    spacecraft = args.dynamics_model.spacecraft
    SimulationModel.InterlinkTerminals.prepare_terminal_endpoints!(model, spacecraft) || return nothing
    any(effector -> SimulationModel.actuation_mode(effector) === :mounted, args.control_model.control_effectors) ||
        return nothing
    driven = ["spacecraft $satellite at mounted actuator positions $(join(sort!(unique(last.(endpoints))), ", "))"
              for (satellite, endpoints) in enumerate(model.terminal_endpoints) if !isempty(endpoints)]
    @info "Interlinks drive their terminal hardware for the whole run ($(join(driven, "; "))): a " *
        "mounted-actuation controller's levels for those terminals apply nothing." _id=:interlink_driven_terminals maxlog=1
    return nothing
end

"""
    _validate_articulated_spacecraft!(args, solver_mode)

Setup-time guards for articulated spacecraft (each throws an `ArgumentError`). A no-op when no spacecraft has a non-fixed
joint. Builds each tree once so tree and attachment-point errors surface here.
"""
Base.@nospecializeinfer function _validate_articulated_spacecraft!(args, solver_mode::Symbol)
    @nospecialize
    _any_articulated_spacecraft(args) || return nothing
    if !args.mission_configuration.orientation_sim
        throw(ArgumentError(
            "Articulated spacecraft (non-fixed Joint) require MissionConfiguration orientation_sim=true: the joint dynamics couple to the bus attitude."
        ))
    end
    if !(solver_mode in (:tsit5, :auto_stiff, :rodas5p, :dp8))
        throw(ArgumentError(
            "Articulated spacecraft support the first-order single-RHS solver modes :tsit5, :auto_stiff, :rodas5p and :dp8; " *
            "solver mode $(repr(solver_mode)) (split, multirate, symplectic and gravity-backbone routes) is not supported."
        ))
    end
    # The state is a ComponentVector with one equally sized block per spacecraft, so a constellation
    # holding an articulated spacecraft must be all articulated with the same link and joint counts.
    shapes = Tuple{Bool, Int, Int, Int}[]
    for sc in args.dynamics_model.spacecraft
        art = _spacecraft_articulated(sc)
        tree = art ? SimulationModel.build_articulated_tree(sc; prop_mass=sc.prop_mass) : nothing
        push!(shapes, (art, length(sc.links), art ? tree.nq : 0, art ? tree.nv : 0))
    end
    if !all(==(first(shapes)), shapes)
        throw(ArgumentError(
            "A run containing an articulated spacecraft requires every spacecraft to be articulated with the same number of links and " *
            "joint coordinates (the state holds one equally sized block per spacecraft); got (articulated, links, nq, nv) = $(shapes)."
        ))
    end
    for (i, sc) in enumerate(args.dynamics_model.spacecraft)
        _spacecraft_articulated(sc) || continue
        if sc.root.rw_assembly.n_wheels > 0
            throw(ArgumentError("Spacecraft $i is articulated and carries reaction wheels; reaction wheels on articulated spacecraft are not supported."))
        end
        if !isempty(sc.root.rw_assembly.cmgs)
            throw(ArgumentError("Spacecraft $i is articulated and carries control moment gyros; control moment gyros on articulated spacecraft are not supported."))
        end
        if _robot_arm_coupling(args, i, 0.0) !== nothing
            throw(ArgumentError("Spacecraft $i is articulated and also has a robot-arm effector; the two multibody paths cannot be combined."))
        end
        if args.simulation_settings.articulated_live_pose_loads
            for effector in args.dynamics_model.dynamic_effectors
                if effector isa SimulationModel.AerodynamicCoefficientMeshSurrogate && effector.root_only
                    throw(ArgumentError(
                        "Spacecraft $i is articulated with articulated_live_pose_loads=true and the dynamic effectors include a whole-vehicle " *
                        "(root_only) AerodynamicCoefficientMeshSurrogate: a whole-vehicle fit bakes in the configured geometry and is wrong once " *
                        "a joint moves. Use per-link surrogates, a link-based aero model, or turn articulated_live_pose_loads off."
                    ))
                end
            end
        end
        if !args.simulation_settings.articulated_live_pose_loads
            for effector in args.dynamics_model.dynamic_effectors
                if SimulationModel.DynamicEffectors.GravityEffectors.gravity_gradient_requested(effector)
                    throw(ArgumentError(
                        "Spacecraft $i is articulated and $(nameof(typeof(effector))) requests a gravity-gradient torque, which the default articulated " *
                        "mode cannot apply (a gravity effector's flag is dropped, and GravityGradientTorqueModel would use the configured inertia_tensor " *
                        "on the root and count the inter-body part twice). Set SimulationSettings(articulated_live_pose_loads=true), which applies " *
                        "per-body gravity gradient from the link inertias, or remove the gravity-gradient request."
                    ))
                end
            end
        end
        link_sum = sum(l.m for l in sc.links)
        if !isapprox(sc.dry_mass, link_sum; rtol=1.0e-9)
            throw(ArgumentError(
                "Spacecraft $i is articulated and its dry_mass ($(sc.dry_mass) kg) differs from the sum of its link masses ($(link_sum) kg); " *
                "the articulated model uses the link masses, so dry_mass must equal their sum."
            ))
        end
        tree = SimulationModel.build_articulated_tree(sc; prop_mass=sc.prop_mass)
        offset = any(l -> l === sc.root, sc.links) ? 0 : 1
        for effector in _all_gnc_effectors(args)
            bound = _effector_spacecraft_index(effector)
            if bound isa Integer && bound != i
                continue
            end
            for idx in _effector_controlled_panel_links(effector)
                1 <= idx <= length(sc.links) || continue
                if tree.body_of_link[idx + offset] != 1
                    throw(ArgumentError(
                        "Spacecraft $i: effector $(nameof(typeof(effector))) drives link $idx kinematically (panel angle control), but that link belongs to a moving " *
                        "body of the articulated tree. Kinematic panel control works on :fixed links of the root body only; joint motors are not implemented yet."
                    ))
                end
            end
        end
    end
    return nothing
end

Base.@nospecializeinfer function _initialize_articulated_runtimes!(p)
    @nospecialize
    args = p.args
    n_sats = length(args.dynamics_model.spacecraft)
    runtimes = p.shared_buffers.articulated_runtimes
    resize!(runtimes, n_sats)
    fill!(runtimes, nothing)
    any_art = false
    for (i, sc) in enumerate(args.dynamics_model.spacecraft)
        _spacecraft_articulated(sc) || continue
        runtimes[i] = SimulationModel.ArticulatedRuntime(SimulationModel.build_articulated_tree(sc; prop_mass=sc.prop_mass))
        any_art = true
    end
    p.shared_buffers.articulated_present[] = any_art
    p.shared_buffers.articulated_live_loads[] = any_art && args.simulation_settings.articulated_live_pose_loads
    if any_art && _rhs_env_config(p).execution_mode == :flat_constellation_effector_queue
        throw(ArgumentError(
            "A forced flat RHS plan is not supported with articulated spacecraft; use auto, serial or satellite."
        ))
    end
    return nothing
end

# The flat constellation queue accumulates and assembles loads outside the per-satellite loop
# the articulated path hooks into, so articulated runs reroute it to the per-satellite batch route.
@inline function _articulated_plan_guard(plan::SimulationModel.RhsExecutionPlan, p)::SimulationModel.RhsExecutionPlan
    plan.mode == :flat_constellation_effector_queue || return plan
    (p !== nothing && hasproperty(p, :shared_buffers) &&
        (p.shared_buffers.articulated_present[] || p.shared_buffers.attachments_present[] ||
         p.shared_buffers.external_present[])) || return plan
    return (
        mode=:satellite_batch,
        allotment=1,
        scheduler=:static,
        dominant_axis=:satellite,
        policy_applied=true,
        effector_decision=_with_serial_effector_decision(plan.effector_decision),
    )
end

# ---------------------------------------------------------------------------
# Compliant attachments (`SpacecraftModel.attachments`)
# ---------------------------------------------------------------------------
#
# A spacecraft carries attachments if and only if its `attachments` list is not empty. Everything
# below is skipped for every other spacecraft, so runs without attachments are unchanged.

@inline _spacecraft_has_attachments(sc)::Bool = !isempty(sc.attachments)

@inline function _any_attachments(args)::Bool
    @inbounds for sc in args.dynamics_model.spacecraft
        _spacecraft_has_attachments(sc) && return true
    end
    return false
end

"""
    _validate_attachments!(args, solver_mode)

Setup-time guards for spacecraft with compliant attachments (each throws an `ArgumentError`). A no-op
when no spacecraft has attachments. Supported: `orientation_sim=true`, the first-order single-RHS solver
modes `:tsit5`, `:auto_stiff`, `:rodas5p` and `:dp8`, rigid or articulated spacecraft, and constellations
in which every spacecraft has the same attachment body count (equal state blocks). Refused: a robot-arm
effector on the same spacecraft, an attachment whose link is not in the spacecraft, and a model without a
joint to the mount (parent 0).
"""
Base.@nospecializeinfer function _validate_attachments!(args, solver_mode::Symbol)
    @nospecialize
    _any_attachments(args) || return nothing
    if !args.mission_configuration.orientation_sim
        throw(ArgumentError(
            "Compliant attachments require MissionConfiguration orientation_sim=true: the mount frame follows the spacecraft attitude."
        ))
    end
    if !(solver_mode in (:tsit5, :auto_stiff, :rodas5p, :dp8))
        throw(ArgumentError(
            "Compliant attachments support the first-order single-RHS solver modes :tsit5, :auto_stiff, :rodas5p and :dp8; " *
            "solver mode $(repr(solver_mode)) (split, multirate, symplectic and gravity-backbone routes) is not supported. " *
            "Compliant meshes are stiff: prefer :auto_stiff or :rodas5p when the joint stiffness makes the fastest attachment mode " *
            "much faster than the orbit and attitude dynamics."
        ))
    end
    counts = [SimulationModel.attachment_total_body_count(sc) for sc in args.dynamics_model.spacecraft]
    if !all(==(first(counts)), counts)
        throw(ArgumentError(
            "A run containing a spacecraft with compliant attachments requires every spacecraft to carry the same number of attachment bodies " *
            "(the state holds one equally sized block per spacecraft); got attachment body counts $(counts)."
        ))
    end
    for (i, sc) in enumerate(args.dynamics_model.spacecraft)
        _spacecraft_has_attachments(sc) || continue
        if _robot_arm_coupling(args, i, 0.0) !== nothing
            throw(ArgumentError("Spacecraft $i has compliant attachments and also a robot-arm effector; the two compliant-body paths cannot be combined."))
        end
        for (k, a) in pairs(sc.attachments)
            if !(a.link === sc.root || any(l -> l === a.link, sc.links))
                throw(ArgumentError("Spacecraft $i attachment $k is mounted on a link that is not one of the spacecraft's links."))
            end
            if !any(j -> j.parent == 0, a.model.joints)
                throw(ArgumentError("Spacecraft $i attachment $k has no joint with parent == 0: nothing attaches it to the mount."))
            end
        end
    end
    return nothing
end

Base.@nospecializeinfer function _initialize_attachment_runtimes!(p)
    @nospecialize
    args = p.args
    n_sats = length(args.dynamics_model.spacecraft)
    runtimes = p.shared_buffers.attachment_runtimes
    resize!(runtimes, n_sats)
    fill!(runtimes, nothing)
    any_att = false
    for (i, sc) in enumerate(args.dynamics_model.spacecraft)
        _spacecraft_has_attachments(sc) || continue
        tree = _spacecraft_articulated(sc) ? SimulationModel.build_articulated_tree(sc; prop_mass=sc.prop_mass) : nothing
        runtimes[i] = SimulationModel.build_attachment_runtime(sc, tree)
        any_att = true
    end
    p.shared_buffers.attachments_present[] = any_att
    if any_att && _rhs_env_config(p).execution_mode == :flat_constellation_effector_queue
        throw(ArgumentError(
            "A forced flat RHS plan is not supported with compliant attachments; use auto, serial or satellite."
        ))
    end
    return nothing
end

# Ordered setup phases used by the execution coordinator.
# Run-once setup is not specialized on the configuration type: @nospecialize gives one compiled copy for
# every configuration and Base.@nospecializeinfer stops inference from rerunning per configuration. The
# solve stays specialized behind the function barrier `_solve_run_interval!`.

Base.@nospecializeinfer function _validate_run_models!(args, solver_mode)
    @nospecialize
    # Typed pipeline is SI-native (meters, seconds, kilograms). The
    # `simulation_settings.normalize` field is legacy-only and rejected by default.
    _enforce_typed_normalize_policy!(args)
    _validate_articulated_spacecraft!(args, solver_mode)
    _validate_attachments!(args, solver_mode)
    _validate_contact_coupling!(args, solver_mode)
    _validate_external_propagators!(args, solver_mode)
    _validate_interlinks!(args, solver_mode)
    _validate_data_parts!(args)
    _warn_repeated_spacecraft_ids(args)
    _validate_orientation_inertia!(args)
    _validate_thermal_model_support!(args)
    _validate_ephemerides_support!(args)
    # Before any callback, model or density setup, and before a resumed run that
    # is already at its end skips the solve. `_solve_with_solver_policy` checks
    # again for problems solved directly.
    if solver_mode === :gravity_backbone_split
        reject_reason = _gravity_backbone_reject_reason(args)
        isnothing(reject_reason) || throw(ArgumentError(reject_reason))
    end
    _warn_density_without_atmospheric_effector(args)
    return nothing
end

Base.@nospecializeinfer function _prepare_run_runtime!(args, @nospecialize(initial_conditions), solver_mode)
    @nospecialize
    # The solver holds the plain state vector, read through this layout, so its
    # compiled code does not depend on the spacecraft count (StateViews). Runs
    # with callbacks of the user's hold it too: a solver holding the named state
    # rounds differently on some CPUs, so adding a callback would move the
    # results. The gravity backbone integrates its own split state and has none.
    layout = solver_mode === :gravity_backbone_split ? nothing : SimulationModel.state_layout(initial_conditions)
    p = SimulationModel.ODEParams(n_sats=length(args.dynamics_model.spacecraft), args=args, state_layout=layout)
    # Before any setup that evaluates a model: the hooks are checked against the
    # exact argument types of this run's state and parameters.
    _validate_model_hooks!(args, initial_conditions, p, solver_mode)
    _initialize_in_atmosphere_flags!(p, initial_conditions)
    # Snapshot env-derived runtime config (policy/RHS-plan/callback knobs) once,
    # inside the active SimulationEngineConfig override scope, so hot paths read
    # typed struct fields instead of re-parsing process-global ENV per RHS call.
    _initialize_runtime_env_config!(p)
    _initialize_heat_rate_buffers!(p)
    _initialize_save_cache_buffers!(p)
    _initialize_density_model_instances!(p)
    _initialize_density_cache_buffers!(p)
    _initialize_gram_isolated_pool_buffers!(p)
    _initialize_harmonics_workspace_buffers!(p)
    _initialize_nbody_workspace_buffers!(p)
    _initialize_aero_workspace_buffers!(p)
    _initialize_articulated_runtimes!(p)
    _initialize_attachment_runtimes!(p)
    _initialize_external_runtimes!(p, initial_conditions)
    _initialize_nbody_ephemeris_cache_buffer!(p)
    _initialize_srp_sun_cache_buffer!(p)
    _initialize_planet_frame_cache_buffer!(p)
    _initialize_spice_rhs_memo_mode!(p)
    _reset_spice_runtime_counters!(p)
    _reset_spice_rhs_memo!(p)
    p.shared_buffers.debug_control[] = _engine_env_get("SPACEAGORA_DEBUG_CONTROL", "0") == "1"
    p.shared_buffers.debug_initial_derivative[] = _engine_env_get("SPACEAGORA_DEBUG_INITIAL_DERIVATIVE", "0") == "1"
    return p
end

Base.@nospecializeinfer function _prepare_run_ephemerides!(args, p)
    @nospecialize
    ephemerides_model = args.environment_model.ephemerides_model
    et_start = SimulationModel.EphemeridesModels.ephemerides_epoch_seconds(ephemerides_model, args.initial_time)
    p.shared_buffers.et_start[] = et_start
    args.environment_model.planet.L_PI .= SimulationModel.EphemeridesModels.ephemerides_frame_lpi(ephemerides_model, args.environment_model.planet, et_start)
    if SimulationModel.ephemerides_requires_spice(ephemerides_model)
        Base.Threads.atomic_add!(p.shared_buffers.spice_runtime_counters.planet_pxform_runtime_calls, 1)
    end
    mission_end = args.mission_configuration.mission_time
    _initialize_nbody_ephemeris_cache!(p, et_start, mission_end)
    _initialize_srp_sun_ephemeris_cache!(p, et_start, mission_end)
    _initialize_planet_frame_ephemeris_cache!(p, et_start, mission_end)
    # The table builds above call SPICE directly; count only what the solve does.
    _reset_direct_spice_call_counts!()
    return mission_end
end

function _prepare_run_execution_policy!(p, u_start, args)
    p.shared_buffers.interlink_per_spacecraft[] = _interlink_per_spacecraft(args.interlink_model)
    # Contact owns mutable native scratch and always uses its pinned serial plan.
    p.shared_buffers.contact_runtime[] === nothing || return nothing
    # Auto-calibration: time candidate execution plans before the solve and pin the
    # fastest one for the duration.  No-ops when budget <= 1, SPACEAGORA_RHS_CALIBRATE=off,
    # or a cached result already exists for this machine + scenario signature.
    # Per-solve refresh of the multibody parallel mode the per-satellite
    # decision reads (see _multibody_parallel_mode).
    SimulationModel.ParallelPolicy.refresh_multibody_parallel_mode!()
    # The sweep times whole plans with the barrier off; no probe may switch it.
    _spin_barrier_tuner_reset!(p.shared_buffers.spin_barrier_tuner, false)
    _calibrate_rhs_plan_if_needed!(p, u_start, args)
    _calibrate_density_callback_width!(p, u_start, args)
    SimulationModel.ParallelPolicy.record_width_cost!()
    # Per-region widths are searched during the solve, never during the sweep
    # above, which times whole plans and would read a search in progress.
    empty!(p.shared_buffers.rhs_region_tuners)
    p.shared_buffers.rhs_region_tuning[] = _rhs_region_width_enabled()
    # Spin-barrier probe (auto): fresh per solve, after the sweep for the same
    # reason, and only where there is more than one thread to dispatch to.
    _spin_barrier_start_solve!(p, p.shared_buffers.spin_barrier_tuner,
        _rhs_env_config(p).harmonics_batch_spin_barrier === :auto &&
        SimulationModel.ParallelPolicy.effective_inner_thread_budget() > 1,
        _spin_barrier_workload_key(p))

    # In-run width identification, AFTER the sweep and only where the sweep
    # produced no plan.
    #
    # Both mechanisms drive `rhs_plan_override`, and running them together does
    # not merely duplicate work -- it corrupts the sweep. The sweep measures a
    # candidate by pinning it and calling the RHS; with a trial installed, the
    # RHS wrapper replaces that pin with whichever arm the trial wants next, so
    # every reading the sweep takes belongs to a different plan than the one it
    # believes it is timing. It then caches that verdict, and the bad entry
    # outlives the run. Measured on the 256-satellite fullstack shape at a
    # 3600 s arc with a clean store: identification-before-sweep ran 57% slower
    # than the sweep alone, 15-0 and significant, and the penalty survived
    # warm-up because it was baked into the cached entry.
    #
    # Ordering it after the sweep also makes the division of labour the useful
    # one. The sweep pins a plan when it can separate the candidates by its
    # margin; identification is for the case where it cannot and abstains,
    # which is where a solve is currently left with the runtime heuristic and no
    # measurement behind it.
    if _rhs_identify_enabled() && p.shared_buffers.rhs_plan_override[] === nothing
        p.shared_buffers.rhs_width_trial[] =
            build_rhs_width_trial(p, args.dynamics_model.dynamic_effectors)
    end

    # Every pre-solve probe is done; start history-dependent density models
    # (GRAM perturbed winds) from their seed so the solve does not inherit
    # whatever those probes, or an earlier run on the same instance, queried.
    _reset_density_model_histories!(p)

    return nothing
end
