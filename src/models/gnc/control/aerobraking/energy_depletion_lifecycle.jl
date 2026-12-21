import ..GuidanceHooks

# The shared state is initialized once per run as a link (GNCRuntime), whether the
# controller is paired with guidance or a maximum-depletion controller works alone.
SimulationLifecycle.preflight_control(c::AerobrakingEnergyDepletionControlModel, args; isolate_state) =
    GuidanceHooks._edg_preflight(c, args)
function SimulationLifecycle.atmosphere_transition!(c::AerobrakingEnergyDepletionControlModel, u, p, t, i, inside)
    # The dedicated geodetic boundary callback owns EDG passage transitions.
    return nothing
end

SimulationLifecycle.requires_atmosphere_events(::AerobrakingEnergyDepletionControlModel) = true

# The EDG control is the control model the EDG guidance pairs with (`_edg_preflight`).
GuidanceHooks._is_edg_control(::AerobrakingEnergyDepletionControlModel) = true

# Declared on a spacecraft, the controller is bound to its run position and acts there
# alone, sharing the run-sized state with the guidance and the other copies. Its
# `aoa_effector` holds only the panel link numbers, so the copies share it.
function SimulationLifecycle.bind_spacecraft(m::AerobrakingEnergyDepletionControlModel, sat_idx::Int)
    ids = GuidanceHooks._edg_bound_indices(m.state, sat_idx)
    m.spacecraft_indices == ids && return m
    return AerobrakingEnergyDepletionControlModel(m.config, m.state, m.aoa_effector, ids)
end

GuidanceHooks._edg_declared_indices(m::AerobrakingEnergyDepletionControlModel) = m.spacecraft_indices

GNCRuntime.spacecraft_scope(m::AerobrakingEnergyDepletionControlModel) =
    m.spacecraft_indices === nothing ? GNCRuntime.AllSpacecraft() : GNCRuntime.BoundSpacecraft(m.spacecraft_indices)
