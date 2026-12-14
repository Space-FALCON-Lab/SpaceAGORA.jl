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
            desire=1
        )
    end
    budget = env === nothing ? effective_inner_thread_budget() : env.inner_thread_budget
    min_auto_budget = env === nothing ? auto_thread_min_budget(source) : _snapshot_auto_min_budget(env, source)
    auto_budget_allowed = mode != :auto || budget >= min_auto_budget
    adaptive_enabled = (mode == :auto) && (env === nothing ? adaptive_policy_enabled() : env.adaptive_enabled)
    policy_v2 = env !== nothing && env.policy_v2
    # Permission to thread under an outer split is not an instruction to.
    # See NESTED_INNER_MAX_ITEMS_PER_THREAD.
    nested_inner_declined = policy_v2 && outer_active && allow_with_outer &&
        !_nested_inner_split_pays(num_items, budget)
    # Callback and effector widths are the static rule, min(items, budget).
    # The per-call hint store and the AIMD controller that used to adapt them
    # were removed: the 2026-09-02 paper run shows no case where either won,
    # and R7 already bypassed both through `policy_v2`.
    desire = 1
    if mode == :on
        desire = max(2, budget)
    elseif mode == :auto
        desire = max(1, budget)
    end
    allotment = mode == :off ? 1 : max(1, min(desire, budget))

    use_threads =
        if budget <= 1 || num_items <= 1
            false
        elseif !auto_budget_allowed
            false
        elseif mode == :off
            false
        elseif mode == :on
            true
        elseif outer_active && !allow_with_outer
            false
        elseif nested_inner_declined
            false
        elseif heavy_only && !heavy_work
            false
        else
            num_items >= max(1, threshold)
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
        desire=max(1, desire)
    )
end

@inline function use_threads_policy(
    num_items::Int;
    mode::Symbol,
    threshold::Int,
    heavy_work::Bool=true,
    heavy_only::Bool=false,
    outer_active::Bool=false,
    allow_with_outer::Bool=true,
    source::Symbol=:other
)::Bool
    return thread_policy_decision(
        num_items;
        mode=mode,
        threshold=threshold,
        heavy_work=heavy_work,
        heavy_only=heavy_only,
        outer_active=outer_active,
        allow_with_outer=allow_with_outer,
        source=source
    ).use_threads
end
