function _record_policy_decision!(
    source::Symbol,
    mode::Symbol,
    threshold::Int,
    num_items::Int,
    budget::Int,
    adaptive_enabled::Bool,
    desire::Int,
    allotment::Int,
    outer_active::Bool,
    allow_with_outer::Bool,
    heavy_only::Bool,
    heavy_work::Bool,
    use_threads::Bool
)
    ctx = _active_policy_context()
    lock(ctx.lock) do
        t = ctx.telemetry
        t.decisions_total += 1
        t.threads_enabled_total += use_threads ? 1 : 0
        t.policy_threading_proposed_total += use_threads ? 1 : 0
        t.adaptive_decisions_total += adaptive_enabled ? 1 : 0

        bucket = _telemetry_bucket(source)
        if bucket == :density
            t.density_decisions += 1
            t.density_threads_enabled += use_threads ? 1 : 0
        elseif bucket == :control
            t.control_decisions += 1
            t.control_threads_enabled += use_threads ? 1 : 0
        elseif bucket == :multibody
            t.multibody_decisions += 1
            t.multibody_threads_enabled += use_threads ? 1 : 0
        else
            t.other_decisions += 1
            t.other_threads_enabled += use_threads ? 1 : 0
        end

        t.last_source = source
        t.last_mode = mode
        t.last_threshold = max(1, threshold)
        t.last_num_items = max(0, num_items)
        t.last_budget = max(1, budget)
        t.last_adaptive_enabled = adaptive_enabled
        t.last_desire = max(1, desire)
        t.last_allotment = max(1, allotment)
        t.last_outer_active = outer_active
        t.last_allow_with_outer = allow_with_outer
        t.last_heavy_only = heavy_only
        t.last_heavy_work = heavy_work
        t.last_use_threads = use_threads
    end
    return nothing
end

function reset_policy_telemetry!()
    ctx = _active_policy_context()
    lock(ctx.lock) do
        ctx.telemetry = PolicyTelemetry()
    end
    return nothing
end

function policy_telemetry_snapshot()
    ctx = _active_policy_context()
    lock(ctx.lock) do
        t = ctx.telemetry
        return (
            decisions_total=t.decisions_total,
            threads_enabled_total=t.threads_enabled_total,
            policy_threading_proposed_total=t.policy_threading_proposed_total,
            policy_threading_dispatched_total=t.policy_threading_dispatched_total,
            policy_discarded_by_route_total=t.policy_discarded_by_route_total,
            adaptive_decisions_total=t.adaptive_decisions_total,
            density_decisions=t.density_decisions,
            density_threads_enabled=t.density_threads_enabled,
            control_decisions=t.control_decisions,
            control_threads_enabled=t.control_threads_enabled,
            multibody_decisions=t.multibody_decisions,
            multibody_threads_enabled=t.multibody_threads_enabled,
            other_decisions=t.other_decisions,
            other_threads_enabled=t.other_threads_enabled,
            last_source=String(t.last_source),
            last_mode=String(t.last_mode),
            last_threshold=t.last_threshold,
            last_num_items=t.last_num_items,
            last_budget=t.last_budget,
            last_adaptive_enabled=t.last_adaptive_enabled,
            last_desire=t.last_desire,
            last_allotment=t.last_allotment,
            last_outer_active=t.last_outer_active,
            last_allow_with_outer=t.last_allow_with_outer,
            last_heavy_only=t.last_heavy_only,
            last_heavy_work=t.last_heavy_work,
            last_use_threads=t.last_use_threads,
            observations_total=t.observations_total,
            last_elapsed_ns=t.last_elapsed_ns,
            elapsed_ns_total=t.elapsed_ns_total,
            threaded_elapsed_ns_total=t.threaded_elapsed_ns_total,
            serial_elapsed_ns_total=t.serial_elapsed_ns_total,
            rhs_plan_source=String(t.rhs_plan_source),
            rhs_plan_mode=String(t.rhs_plan_mode),
            rhs_plan_allotment=t.rhs_plan_allotment,
            rhs_plan_scheduler=String(t.rhs_plan_scheduler),
            rhs_plan_sweep_ns=t.rhs_plan_sweep_ns,
            rhs_plan_sweeps_total=t.rhs_plan_sweeps_total,
            rhs_confirm_state=String(t.rhs_confirm_state),
            rhs_confirm_k=t.rhs_confirm_k,
            rhs_confirm_n_pin=t.rhs_confirm_n_pin,
            rhs_confirm_n_heur=t.rhs_confirm_n_heur,
            rhs_confirm_pin_median_ns=t.rhs_confirm_pin_median_ns,
            rhs_confirm_heur_median_ns=t.rhs_confirm_heur_median_ns,
            callback_width_density=t.callback_width_density,
            callback_width_density_static=t.callback_width_density_static,
        )
    end
end

"""
    record_rhs_plan_selection!(source::Symbol, mode::Symbol, allotment::Integer,
                              scheduler::Symbol=:none; sweep_ns::Real=0.0)

Record which RHS execution plan pre-solve calibration installed, so the choice
survives the solve and can be read back through
[`policy_telemetry_snapshot`](@ref). `source` is `:cache` when the plan came from
the calibration cache and `:sweep` when it was measured by a fresh route sweep;
a `:sweep` record also stores `sweep_ns` (the sweep's wall time) and counts one
sweep in this context.

Accounting only — no policy path reads these fields back.
"""
function record_rhs_plan_selection!(
    source::Symbol,
    mode::Symbol,
    allotment::Integer,
    scheduler::Symbol=:none;
    sweep_ns::Real=0.0
)
    ctx = _active_policy_context()
    lock(ctx.lock) do
        t = ctx.telemetry
        t.rhs_plan_source = source
        t.rhs_plan_mode = mode
        t.rhs_plan_allotment = Int64(max(0, allotment))
        t.rhs_plan_scheduler = scheduler
        if source === :sweep
            t.rhs_plan_sweep_ns = Float64(sweep_ns)
            t.rhs_plan_sweeps_total += 1
        end
    end
    return nothing
end

"""
    record_rhs_confirm_state!(state::Symbol, k, n_pin, n_heur, pin_median_ns, heur_median_ns)

Record the A/B confirmation state of a pinned RHS plan so it can be read back
through [`policy_telemetry_snapshot`](@ref). Accounting only.
"""
function record_rhs_confirm_state!(state::Symbol, k::Integer, n_pin::Integer, n_heur::Integer,
                                   pin_median_ns::Real, heur_median_ns::Real)
    ctx = _active_policy_context()
    lock(ctx.lock) do
        t = ctx.telemetry
        t.rhs_confirm_state = state
        t.rhs_confirm_k = Int64(k)
        t.rhs_confirm_n_pin = Int64(n_pin)
        t.rhs_confirm_n_heur = Int64(n_heur)
        t.rhs_confirm_pin_median_ns = Float64(pin_median_ns)
        t.rhs_confirm_heur_median_ns = Float64(heur_median_ns)
    end
    return nothing
end

"""
    record_callback_width_selection!(source::Symbol, chosen::Integer, static::Integer)

Record the outcome of pre-solve callback width calibration for `source`
(`:density` today): `chosen` is the pinned width, 0 when the static width was
retained. Accounting only.
"""
function record_callback_width_selection!(source::Symbol, chosen::Integer, static::Integer)
    ctx = _active_policy_context()
    lock(ctx.lock) do
        t = ctx.telemetry
        if source === :density
            t.callback_width_density = Int64(max(0, chosen))
            t.callback_width_density_static = Int64(max(0, static))
        end
    end
    return nothing
end
