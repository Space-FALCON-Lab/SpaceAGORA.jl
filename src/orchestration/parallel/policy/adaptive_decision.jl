"""
How many items one inner thread may be asked to carry when the split is NESTED
under an active outer split, before V2 declines the split as not worth taking.

`allow_inner_with_outer` grants PERMISSION to thread inside an outer split; it
was read as an instruction to. On mcgrid_16sat_8mc (samples of a 16-spacecraft
constellation, an outer split of 8 on 32 threads, so a per-sample inner budget
of `fld(32, 8) = 4`) the density callback threaded 16 satellites across those 4
threads on every call, and the split cost more than it returned. That is not an
adaptive-routing failure: `outer_inner_static` is the same flag with no adaptive
routing at all and loses by nearly the same margin, which is what says the flag
is wrong at that point rather than the router.

Reproduced at reduced scale on a 12-core box (3 samples of 16 spacecraft, 12
threads, outer split 3, so the same inner budget of 4): the pinned pair differs
only in this flag and measures 7.302 s with it against 4.690 s without
(9 repeats, medians), with `policy_threads_enabled_total` 825 against 0.

The factor is ASSUMED, not derived from a cost model, and it is the one the
code already applies to a nested split elsewhere: `_dynamic_effector_decision`
halves the per-satellite share budget when `outer_active && allow_with_outer`
(simulation/engine/setup.jl), on the reasoning that a thread nested under an
outer split is worth about half an un-nested one. The same factor is applied
here to the gate rather than to the width: a nested split is taken only while
its budget covers at least half the items it would have to spread.

Two is also the smallest whole number that declines the reproduced loss: the
density callback's own item count there is 16 on a budget of 4.

A site that has measured its per-item work does not use this gate: the width
model sees the budget and the work and picks the width (`ItemWork`).
"""
const NESTED_INNER_MAX_ITEMS_PER_THREAD = 2

"""
    _nested_inner_split_pays(num_items, budget) -> Bool

Whether an inner split nested under an active outer split can amortize its
per-item tasking. See `NESTED_INNER_MAX_ITEMS_PER_THREAD`.
"""
@inline function _nested_inner_split_pays(num_items::Int, budget::Int)::Bool
    return num_items <= NESTED_INNER_MAX_ITEMS_PER_THREAD * max(1, budget)
end

# `thread_policy_decision` with `env` split out of its keywords. Callers hold
# `env` as a `Union{Nothing, PolicyDecisionEnvConfig}`; passed as a keyword, the
# Union makes the keyword NamedTuple abstract, so the call is dynamic and boxes
# its arguments (~450 B per call, per callback per step). Branching here gives
# each call a concrete keyword type.
@inline thread_policy_decision(num_items::Int, env::Union{Nothing, PolicyDecisionEnvConfig}; kwargs...) =
    env === nothing ? thread_policy_decision(num_items; kwargs..., env=nothing) :
                      thread_policy_decision(num_items; kwargs..., env=env)

@inline function thread_policy_decision(
    num_items::Int;
    mode::Symbol,
    threshold::Int,
    heavy_work::Bool=true,
    heavy_only::Bool=false,
    outer_active::Bool=false,
    allow_with_outer::Bool=true,
    source::Symbol=:other,
    work::ItemWork=NO_ITEM_WORK,
    env::Union{Nothing, PolicyDecisionEnvConfig}=nothing
)
    # One OS thread: nothing here can thread, and the two ENV reads below
    # (budget, minimum auto budget) would be spent re-deriving that on every
    # call -- once per callback source per RHS call on a serial coordinator,
    # and on every one-thread pool worker. Measured at t = 1 on the light set:
    # every adaptive profile ran 2-10 % over the serial profile with nothing to
    # decide (TRX50 L9: 9.0-9.1 s against 8.2 s).
    if Base.Threads.nthreads() <= 1
        # The decision is still a decision: it is counted in the telemetry
        # (decisions_total, the per-source buckets) exactly as the full path
        # counts it -- one lock, no ENV read -- so callers and tests that read
        # policy_telemetry_snapshot() see the same counts at one thread.
        one_thread_adaptive = (mode == :auto) && env !== nothing && env.adaptive_enabled
        _record_policy_decision!(
            source, mode, max(1, threshold), max(0, num_items), 1, one_thread_adaptive, 1, 1,
            outer_active, allow_with_outer, heavy_only, heavy_work, false,
        )
        return (
            use_threads=false,
            allotment=1,
            budget=1,
            mode=mode,
            threshold=max(1, threshold),
            num_items=max(0, num_items),
            adaptive_enabled=one_thread_adaptive,
            desire=1,
            modeled=false
        )
    end
    budget = env === nothing ? effective_inner_thread_budget() : env.inner_thread_budget
    adaptive_enabled = (mode == :auto) && (env === nothing ? adaptive_policy_enabled() : env.adaptive_enabled)
    policy_v2 = env !== nothing && env.policy_v2
    # A site that has measured its per-item work lets the width model choose in
    # place of the fixed rules: the item threshold, the minimum budget, the
    # nested-split gate and the light-work classification of `heavy_only`. The
    # caller confirms the choice with a trial (`width_trial!`), so a wrong
    # prediction costs a few regions, not the run.
    measured = item_work_ready(work)
    declined = (outer_active && !allow_with_outer) || (heavy_only && !heavy_work && !measured)
    modeled = mode == :auto && policy_v2 && budget > 1 && num_items > 1 && !declined && measured
    # Callback and effector widths are the static rule, min(items, budget).
    # The per-call hint store and the AIMD controller that used to adapt them
    # were removed: the 2026-09-02 paper run shows no case where either won,
    # and R7 already bypassed both through `policy_v2`.
    desire = 1
    if modeled
        desire = predicted_widths(work, num_items, budget)[1]
    elseif mode == :on
        desire = max(2, budget)
    elseif mode == :auto
        desire = max(1, budget)
    end
    allotment = mode == :off ? 1 : max(1, min(desire, budget))

    use_threads =
        if budget <= 1 || num_items <= 1
            false
        elseif mode == :off
            false
        elseif mode == :on
            true
        elseif declined
            false
        elseif modeled
            desire > 1
        else
            min_auto_budget = env === nothing ? auto_thread_min_budget(source) : _snapshot_auto_min_budget(env, source)
            # Permission to thread under an outer split is not an instruction to.
            # See NESTED_INNER_MAX_ITEMS_PER_THREAD.
            nested_inner_declined = policy_v2 && outer_active && allow_with_outer &&
                !_nested_inner_split_pays(num_items, budget)
            budget >= min_auto_budget && !nested_inner_declined && num_items >= max(1, threshold)
        end

    allotted = use_threads ? allotment : 1
    _record_policy_decision!(
        source,
        mode,
        threshold,
        num_items,
        budget,
        adaptive_enabled,
        desire,
        allotted,
        outer_active,
        allow_with_outer,
        heavy_only,
        heavy_work,
        use_threads
    )
    return (
        use_threads=use_threads,
        allotment=allotted,
        budget=budget,
        mode=mode,
        threshold=max(1, threshold),
        num_items=max(0, num_items),
        adaptive_enabled=adaptive_enabled,
        desire=max(1, desire),
        modeled=modeled
    )
end
