# The whole-solve thread budget, searched while the solve runs.
#
# `ParallelPolicy.SolveWidthTrial` decides from step times; this file times the
# accepted steps, applies the budget it returns and undoes it when the solve ends.
# A narrower budget changes only which threads run which items, never the
# arithmetic, so the final state is the same at every budget (see
# docs/contributing/parallel_internals.md for the pieces that read the budget).

# Whether the solve's budget comparison is still running, so that no other tuner
# changes what it compares.
@inline function _solve_width_comparing(p)::Bool
    t = p.shared_buffers.solve_width[]
    return t !== nothing && !SimulationModel.ParallelPolicy.solve_width_finished(t::SimulationModel.ParallelPolicy.SolveWidthTrial)
end

# SPACEAGORA_SOLVE_WIDTH_FORCE: "16,2/8" cycles count 16 on the starting route,
# then count 8 on route 2, block by block. Arms the run does not have are dropped.
function _solve_width_forced_arms(routes::Int, full::Int)::Vector{Tuple{Int, Int}}
    raw = strip(_engine_env_get_with_env_fallback("SPACEAGORA_SOLVE_WIDTH_FORCE", ""))
    isempty(raw) && return Tuple{Int, Int}[]
    arms = map(split(raw, ",")) do tok
        r, c = occursin('/', tok) ? parse.(Int, split(strip(tok), "/")) : (1, parse(Int, strip(tok)))
        return (r, min(c, full))
    end
    return filter(a -> a[1] <= routes && a[2] >= 1, arms)
end

# Whether this run may search a budget at all, from what is known before the
# solve: a budget the caller or the campaign has fixed, another solve in the
# process, or a plan that does not thread must stay as it is.
function _solve_width_eligible(p)::Bool
    PP = SimulationModel.ParallelPolicy
    lowercase(strip(_engine_env_get_with_env_fallback("SPACEAGORA_SOLVE_WIDTH_TRIAL", "1"))) in ("0", "off", "false", "no") && return false
    Threads.nthreads() > 1 || return false
    PP.effective_inner_thread_budget() > 1 || return false
    PP.outer_parallel_active() && return false
    PP.spin_barrier_allowed() || return false
    forced = PP.forced_plan()
    (forced.rhs_width !== nothing || forced.trial === false) && return false
    strip(_engine_env_get_with_env_fallback("SPACEAGORA_INNER_THREAD_BUDGET", "0")) in ("", "0") || return false
    p.shared_buffers.contact_runtime[] === nothing || return false
    return true
end

# The budget `budget` for the rest of the solve (0 = the rules'). The context's
# knob is read by `effective_inner_thread_budget`; the run's snapshot of it and
# the per-step plan cache are rebuilt so that nothing keeps the old budget.
function _set_solve_width_budget!(p, budget::Int)::Nothing
    PP = SimulationModel.ParallelPolicy
    PP._active_policy_context().solve_width_budget = budget
    sb = p.shared_buffers
    penv = sb.policy_env_config[]
    if penv !== nothing
        sb.policy_env_config[] = SimulationModel.PolicyDecisionEnvConfig(
            PP.effective_inner_thread_budget(), ntuple(i -> getfield(penv, i + 1), fieldcount(typeof(penv)) - 1)...)
    end
    sb.rhs_plan_step_cache[] = nothing
    return nothing
end

const _SOLVE_WIDTH_ROUTE_MODES = (:flat_constellation_effector_queue, :satellite_batch)

mutable struct SolveWidthHook
    p::Any
    trial::SimulationModel.ParallelPolicy.SolveWidthTrial
    full::Int
    log::Union{Nothing, IO}
    started::Bool          # false until the spin-barrier probe has settled
    first_step::Bool
    last_ns::UInt64
    last_gc::UInt64
    last_nf::Int
    start_ns::UInt64
    t_start::Float64
    t_end::Float64
    # Whether the arm's route is pinned as the plan override, and the active
    # spacecraft count the pinned starting plan was computed for.
    pin::Bool
    active::Int
    saved_budget::Int
    saved_override::Any
end

# The plan an arm pins. The starting route is what the rules would choose at
# the arm's budget, which needs the override out of the way, and runs the flat
# queue statically when that is the route (a pinned override honors the
# scheduler, the rules' plan leaves it to the environment: 0.9% on 4096 spacecraft).
function _solve_width_plan(h::SolveWidthHook, arm)
    route = h.trial.routes[arm.route]
    route === :flat_constellation_effector_queue && return _make_calib_flat_plan(arm.count, :static)
    route === :satellite_batch && return _make_calib_satellite_batch_plan(arm.count)
    p = h.p
    # No RHS call may happen between this line and the caller's setting of the
    # override: it would run on the rules' plan instead of an arm's.
    p.shared_buffers.rhs_plan_override[] = nothing
    dm = p.args.dynamics_model
    plan = _rhs_execution_plan_uncached(p.args, p, dm.dynamic_effectors, length(dm.spacecraft))
    return plan.mode === :flat_constellation_effector_queue ? merge(plan, (scheduler = :static,)) : plan
end

# Runs the next steps on `arm`: its budget, then its plan.
function _solve_width_apply!(h::SolveWidthHook, arm)
    _set_solve_width_budget!(h.p, arm.count < h.full ? arm.count : 0)
    if h.pin
        h.p.shared_buffers.rhs_plan_override[] = _solve_width_plan(h, arm)
        h.p.shared_buffers.rhs_plan_step_cache[] = nothing
    end
    return nothing
end

# Gives back the budget and plan the run had before the search.
function _solve_width_release!(h::SolveWidthHook)
    h.pin = false
    h.p.shared_buffers.rhs_plan_override[] = h.saved_override
    _set_solve_width_budget!(h.p, h.saved_budget)
    return nothing
end

# The tuner has settled: publish the trial and run on its first arm.
function _solve_width_begin!(h::SolveWidthHook)
    h.started = true
    h.p.shared_buffers.solve_width[] = h.trial
    h.active = count(identity, h.p.is_active)
    arm = h.trial.arms[h.trial.running]
    _solve_width_apply!(h, arm)
    arm.count < h.full && Polyester.ThreadingUtilities.sleep_all_tasks()
    return nothing
end

# The affect of the run's callback: one call per accepted step, on the solver's
# own thread, between force evaluations. It reads times and counters, and moves
# the arm; it changes no state, step size or event.
function (h::SolveWidthHook)(integrator)
    trial = h.trial
    PP = SimulationModel.ParallelPolicy
    sbt = h.p.shared_buffers.spin_barrier_tuner
    if !h.started
        # The tuner settles first (its probe would otherwise be compared as an arm effect).
        sbt.enabled && sbt.probing || _solve_width_begin!(h)
        h.last_ns, h.last_gc, h.last_nf = time_ns(), Base.gc_time_ns(), Int(integrator.stats.nf)
        return nothing
    end
    if h.pin
        # A pinned starting plan depends on how many spacecraft are active.
        n = count(identity, h.p.is_active)
        if n != h.active
            h.active = n
            _solve_width_apply!(h, trial.arms[trial.running])
        end
    end
    PP.solve_width_finished(trial) && return nothing
    now = time_ns()
    gc = Base.gc_time_ns()
    nf = Int(integrator.stats.nf)
    if !PP.spin_barrier_allowed()
        # Another solve started in this process: its threads are not ours to give back.
        _solve_width_release!(h)
        trial.trying = false
        empty!(trial.forced)
        return nothing
    end
    ran = trial.arms[trial.running]
    seconds = Float64(max(Int64(now - h.last_ns) - Int64(gc - h.last_gc), 0)) * 1e-9
    t = Float64(integrator.t)
    next = trial.arms[PP.observe!(trial, seconds; forces=nf - h.last_nf, sample=!h.first_step,
                                  elapsed_s=Float64(now - h.start_ns) * 1e-9,
                                  progress=(t - h.t_start) / max(h.t_end - h.t_start, eps()))]
    h.log === nothing || println(h.log, t, ',', now - h.last_ns, ',', gc - h.last_gc, ',', nf - h.last_nf, ',',
                                 trial.last_kind, ',', ran.count, ',', Int(trial.last_sampled), ',', trial.routes[ran.route])
    h.first_step = false
    if next != ran
        _solve_width_apply!(h, next)
        # Idle Polyester workers spin on after a narrower budget and hide its gain.
        next.count < ran.count && Polyester.ThreadingUtilities.sleep_all_tasks()
    end
    h.last_ns, h.last_gc, h.last_nf = time_ns(), Base.gc_time_ns(), nf
    return nothing
end

# Whether the run's plan may be pinned for its arms: nothing else has fixed it.
function _solve_width_may_pin(p)::Bool
    sb = p.shared_buffers
    return sb.rhs_plan_override[] === nothing && sb.rhs_width_trial[] === nothing &&
           _rhs_env_config(p).execution_mode == :auto && !sb.adaptation_gated[] &&
           !isempty(p.args.dynamics_model.dynamic_effectors)
end

# The routes a run may search besides the rules' own, `start`: those the calibration
# sweep would have tried.
function _solve_width_routes(p, start)::Vector{Symbol}
    routes = [:start]
    count(identity, p.is_active) >= 2 || return routes
    modes = [c.mode for c in _rhs_plan_candidates(p, p.args.dynamics_model.dynamic_effectors)]
    for m in _SOLVE_WIDTH_ROUTE_MODES
        start.mode !== m && m in modes && push!(routes, m)
    end
    return routes
end

# The callback that searches the arms, or `nothing` when this run does not.
# It starts when the solver does: by then the pre-solve calibration is skipped (see
# `_prepare_run_execution_policy!`). It ends with each solve, restoring the budget and plan
# the run had and closing the step log. With `reuse_derivative` (a Tsit5 solve), the
# callback leaves the derivative the solver computed at the end of a step for the
# next step whenever the planet-frame callback does (`update_planet_frame_callback`):
# this callback changes only the thread budget and the route, which never change a
# force, so it would otherwise keep that derivative from being reused.
function _solve_width_callback(p; reuse_derivative::Bool=false)
    _solve_width_eligible(p) || return nothing
    sb = p.shared_buffers
    reuse = Ref(false)
    holder = Ref{Union{Nothing, SolveWidthHook}}(nothing)
    path = strip(_engine_env_get_with_env_fallback("SPACEAGORA_SOLVE_WIDTH_LOG", ""))
    (isempty(path) || isfile(path)) || write(path, "t,wall_ns,gc_ns,nf,kind,budget,sampled,route\n")
    function initialize(cb, u, t, integrator)
        PP = SimulationModel.ParallelPolicy
        reuse[] = reuse_derivative && SimulationModel.SimulationCallbacks._rhs_cannot_read_planet_lpi(p)
        saved_override = sb.rhs_plan_override[]
        (saved_override !== nothing && saved_override.mode === :serial) && return nothing
        full = PP.effective_inner_thread_budget()
        full > 1 || return nothing
        saved_budget = PP._active_policy_context().solve_width_budget
        # The trial is published (`sb.solve_width`) when the spin-barrier probe
        # has settled; a later segment of a checkpointed run takes it up again.
        trial = sb.solve_width[]
        started = trial !== nothing
        pin = _solve_width_may_pin(p)
        if !started
            dm = p.args.dynamics_model
            routes = pin ? _solve_width_routes(p, _rhs_execution_plan_uncached(p.args, p, dm.dynamic_effectors, length(dm.spacecraft))) : [:start]
            trial = PP.SolveWidthTrial(full; routes, forced=_solve_width_forced_arms(length(routes), full))
        end
        tspan = integrator.sol.prob.tspan
        hook = SolveWidthHook(p, trial, full, isempty(path) ? nothing : open(path, "a"), false, true,
                              time_ns(), Base.gc_time_ns(), Int(integrator.stats.nf), time_ns(),
                              Float64(tspan[1]), Float64(tspan[2]), pin, 0, saved_budget, saved_override)
        holder[] = hook
        # A segment of a checkpointed run starts where the last one stopped; a first
        # segment starts at once unless the spin-barrier probe is still running.
        sbt = sb.spin_barrier_tuner
        (started || !(sbt.enabled && sbt.probing)) && _solve_width_begin!(hook)
        return nothing
    end
    function finalize(cb, u, t, integrator)
        hook = holder[]
        hook === nothing && return nothing
        _solve_width_release!(hook)
        hook.log === nothing || close(hook.log)
        holder[] = nothing
        return nothing
    end
    function affect!(integrator)
        hook = holder[]
        hook === nothing || hook(integrator)
        reuse[] && DiffEqBase.derivative_discontinuity!(integrator, false)
        return nothing
    end
    return DiscreteCallback((u, t, integrator) -> true, affect!; initialize, finalize, save_positions=(false, false))
end

# One `SPACEAGORA_REGION_WIDTH_TRACE` line: the arms the run tried, each with its
# estimated log step-time ratio to the final arm and the error of it, then what the
# trying cost and the arm the solve ended on.
function _print_solve_width_trace(p)::Nothing
    t = p.shared_buffers.solve_width[]
    t === nothing && return nothing
    final = t.running
    name(i) = "$(t.routes[t.arms[i].route])/$(t.arms[i].count)"
    parts = ("$(name(i)) $(round(t.estimate[i] - t.estimate[final]; sigdigits=3)) +- " *
             "$(round(sqrt(max(t.covariance[i, i] + t.covariance[final, final] - 2 * t.covariance[i, final], 0.0)); sigdigits=2))"
             for i in findall(t.tried) if i != final)
    println("[SpaceAGORA] solve width: tried ", join(parts, ", "), "; trying cost ", round(SimulationModel.ParallelPolicy.trying_cost(t); sigdigits=3),
            " s over ", t.switches, " switches; ended on ", name(final))
    return nothing
end
