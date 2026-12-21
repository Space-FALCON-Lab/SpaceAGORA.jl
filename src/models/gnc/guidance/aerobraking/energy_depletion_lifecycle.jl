# The engine owns atmosphere crossings; EDG owns the lifetime of its cached plan.
function _edg_reset_pass!(s::AerobrakingEnergyDepletionState, i::Int)
    s.selected_mode[i] = :inactive
    s.targeting_active[i] = false
    s.safe_low_drag[i] = false
    s.energy_bracketing_evaluated[i] = false
    s.target_energy_jkg[i] = NaN
    s.bracket_min_energy_jkg[i] = NaN
    s.bracket_max_energy_jkg[i] = NaN
    s.heat_load_switches_s[i] = (Inf, Inf)
    s.heat_load_switch_solved[i] = false
    s.heat_load_drag_passage_active[i] = false
    s.targeting_switch_s[i] = Inf
    s.last_switch_solve_t[i] = -Inf
    s.heat_load_entry_time_s[i] = NaN
    s.heat_load_last_reevaluation_s[i] = -Inf
    s.heat_load_security_active[i] = false
    s.heat_load_previous_j_cm2[i] = 0.0
    s.target_perturbation_energy_change_jkg[i] = NaN
    s.targeting_diagnostics[i] = (status=:unplanned,)
    # Keep the cumulative solve count and last measured/commanded telemetry.
    # Propagated heat loads and actuator geometry are not EDG cache state.
    return nothing
end

function _edg_initialize_state!(s::AerobrakingEnergyDepletionState)
    s.control_clock_origin_s = 0.0
    s.control_clock_period_s = NaN
    for i in eachindex(s.selected_mode)
        _edg_reset_pass!(s, i)
        s.energy_bracketing_count[i] = 0
        s.last_alpha_rad[i] = NaN
        s.last_alpha_heat_rate_rad[i] = NaN
        s.last_alpha_structural_rad[i] = NaN
        s.last_heat_rate_w_cm2[i] = NaN
        s.last_heat_load_j_cm2[i] = NaN
        s.last_dynamic_pressure_pa[i] = NaN
        s.last_structural_load_pa[i] = NaN
        s.last_minimum_heat_rate_w_cm2[i] = NaN
        s.last_minimum_structural_load_pa[i] = NaN
        s.last_heat_rate_status[i] = :unobserved
        s.last_structural_load_status[i] = :unobserved
        s.last_heat_budget_status[i] = :unobserved
        s.heat_load_entry_j_cm2[i] = Float64[]
        s.heat_load_exit_j_cm2[i] = Float64[]
        s.last_pass_heat_load_j_cm2[i] = NaN
        s.heat_boundary_inside[i] = nothing
        s.heat_boundary_entry_time_s[i] = NaN
        s.heat_boundary_exit_time_s[i] = NaN
        s.heat_boundary_observed_at_s[i] = NaN
    end
    return nothing
end

# The EDG state and configuration a guidance model runs energy-depletion guidance
# with, or `nothing` for any other guidance model. The EDG guidance family adds a
# method for its `AlgorithmGuidance` binding.
_edg_guidance_pairing(::Any) = nothing
_edg_guidance_pairing(g::AerobrakingEnergyDepletionGuidanceModel) = (state=g.state, config=g.config)

# Whether a control model is the EDG control, which pairs with the EDG guidance.
# ControlHooks, which defines that control type and loads after GuidanceHooks, adds
# the method that returns `true` (control/aerobraking/energy_depletion_lifecycle.jl).
_is_edg_control(::Any) = false

# The run position a model is declared on a spacecraft for, or `nothing` at
# configuration level.
_edg_declared_indices(::Any) = nothing
_edg_declared_indices(g::AerobrakingEnergyDepletionGuidanceModel) = g.spacecraft_indices

# The models of one kind (guidance or control) that own the EDG state: at most one,
# or copies declared on distinct spacecraft that share one state. Returns the
# model, or its first copy; throws when the models would own separate states.
function _edg_single_owner(models)
    length(models) <= 1 && return models
    declared = map(_edg_declared_indices, models)
    state(m) = _is_edg_control(m) ? m.state : _edg_guidance_pairing(m).state
    all(!isnothing, declared) && allunique(declared) && all(m -> state(m) === state(first(models)), models) ||
        throw(ArgumentError(
            "EDG requires at most one guidance model and one control model, with per-spacecraft state."))
    return models[1:1]
end

function _edg_preflight(model, args)
    EDGServices.require_provider()
    n = length(args.dynamics_model.spacecraft)
    # A model declared on a spacecraft may fly in a split member, one spacecraft of a
    # state built for the whole constellation; a configuration-level one owns the run.
    declared = _edg_declared_indices(model) !== nothing
    for field in fieldnames(AerobrakingEnergyDepletionState)
        field in (:control_clock_origin_s, :control_clock_period_s) && continue
        len = length(getfield(model.state, field))
        (declared ? len >= n : len == n) || throw(ArgumentError(declared ?
            "EDG state.$field length must be at least the number of spacecraft ($n)." :
            "EDG state.$field length must match the number of spacecraft ($n)."))
    end
    ss = args.simulation_settings
    (ss.checkpoint_enabled || ss.resume_from_checkpoint) && throw(ArgumentError(
        "EDG does not support checkpoint writing or resume: checkpoints do not contain its pass state."))
    guidance = _edg_single_owner(filter(g -> _edg_guidance_pairing(g) !== nothing, args.guidance_model.guidance_effectors))
    controls = _edg_single_owner(filter(_is_edg_control, args.control_model.control_effectors))
    if !isempty(guidance) && !isempty(controls)
        g, c = _edg_guidance_pairing(only(guidance)), only(controls)
        g.state === c.state || throw(ArgumentError("EDG guidance and control must share the same mutable state."))
        all(f -> isequal(getfield(g.config, f), getfield(c.config, f)),
            fieldnames(AerobrakingEnergyDepletionConfig)) || throw(ArgumentError(
            "EDG guidance and control configurations must agree."))
    elseif isempty(guidance) && :targeting in model.config.guidance_modes
        throw(ArgumentError("EDG targeting control requires its paired guidance model to bracket the target."))
    end
    return nothing
end

SimulationLifecycle.preflight_guidance(g::AerobrakingEnergyDepletionGuidanceModel, args; isolate_state) =
    _edg_preflight(g, args)
# The shared state is initialized once per run as a link (GNCRuntime), before the
# guidance's and control's own initializers, whichever of them the run has.
SimulationLifecycle.atmosphere_transition!(g::AerobrakingEnergyDepletionGuidanceModel, u, p, t, i, inside) =
    nothing # EDG resets at its own geodetic passage surface.

SimulationLifecycle.requires_atmosphere_events(::AerobrakingEnergyDepletionGuidanceModel) = true

# Declared on a spacecraft, the model is bound to its run position (`bind_spacecraft`)
# and acts there alone; the state, sized for the whole run, stays shared by every copy.
_edg_bound_indices(state::AerobrakingEnergyDepletionState, sat_idx::Int) =
    1 <= sat_idx <= length(state.selected_mode) ? (sat_idx,) : throw(ArgumentError(
        "spacecraft $sat_idx is outside the EDG state, which has $(length(state.selected_mode)) spacecraft; " *
        "build the state with num_sats equal to the run's spacecraft count."))

function SimulationLifecycle.bind_spacecraft(m::AerobrakingEnergyDepletionGuidanceModel, sat_idx::Int)
    ids = _edg_bound_indices(m.state, sat_idx)
    m.spacecraft_indices == ids && return m
    return AerobrakingEnergyDepletionGuidanceModel(m.config, m.state, ids)
end

GNCRuntime.spacecraft_scope(m::AerobrakingEnergyDepletionGuidanceModel) =
    m.spacecraft_indices === nothing ? GNCRuntime.AllSpacecraft() : GNCRuntime.BoundSpacecraft(m.spacecraft_indices)
