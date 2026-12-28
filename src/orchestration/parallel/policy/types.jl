Base.@kwdef mutable struct PolicyTelemetry
    decisions_total::Int64 = 0
    threads_enabled_total::Int64 = 0
    # Separate proposed (policy output) from dispatched (actually threaded) so that
    # route overrides — e.g. satellite_batch forcing effector threads off — are visible.
    policy_threading_proposed_total::Int64 = 0
    policy_threading_dispatched_total::Int64 = 0
    policy_discarded_by_route_total::Int64 = 0
    adaptive_decisions_total::Int64 = 0
    density_decisions::Int64 = 0
    density_threads_enabled::Int64 = 0
    control_decisions::Int64 = 0
    control_threads_enabled::Int64 = 0
    multibody_decisions::Int64 = 0
    multibody_threads_enabled::Int64 = 0
    other_decisions::Int64 = 0
    other_threads_enabled::Int64 = 0
    last_source::Symbol = :none
    last_mode::Symbol = :none
    last_threshold::Int64 = 0
    last_num_items::Int64 = 0
    last_budget::Int64 = 0
    last_outer_active::Bool = false
    last_allow_with_outer::Bool = true
    last_heavy_only::Bool = false
    last_heavy_work::Bool = true
    last_use_threads::Bool = false
    last_adaptive_enabled::Bool = false
    last_desire::Int64 = 1
    last_allotment::Int64 = 1
    observations_total::Int64 = 0
    last_elapsed_ns::Int64 = 0
    elapsed_ns_total::Int64 = 0
    threaded_elapsed_ns_total::Int64 = 0
    serial_elapsed_ns_total::Int64 = 0
    # Which RHS execution plan pre-solve calibration installed via
    # `rhs_plan_override`, and how it got there. Recorded by
    # `_record_rhs_plan_selection!` (simulation/engine/rhs_calibration.jl) purely
    # so the choice is observable after the fact: the plan lives in per-solve
    # `shared_buffers` and is otherwise unreachable once the solve returns, which
    # makes "the router picked the wrong route for this workload" impossible to
    # attribute from outside. Read-only accounting; nothing dispatches on these.
    #   rhs_plan_source  :none (never calibrated) | :cache | :sweep
    #   rhs_plan_mode    the plan's own mode, e.g. :satellite_batch or :flat
    rhs_plan_source::Symbol = :none
    rhs_plan_mode::Symbol = :none
    rhs_plan_allotment::Int64 = 0
    #   rhs_plan_scheduler  the plan's inner scheduler (:static/:dynamic), or
    #                       :auto when it defers to the env var. Recorded since
    #                       the scheduler became part of the calibrated plan
    #                       rather than a process-global setting.
    rhs_plan_scheduler::Symbol = :none
    #   rhs_plan_sweep_ns / rhs_plan_sweeps_total  wall time of the route sweep
    #                       that ran in THIS context (0 when the plan came from
    #                       the cache), and how many sweeps ran. Accounting only.
    rhs_plan_sweep_ns::Float64 = 0.0
    rhs_plan_sweeps_total::Int64 = 0
    # A/B confirmation of a freshly pinned plan (rhs_calibration.jl): :none
    # (off / not applicable) | :confirming | :kept | :demoted, and the number of
    # (pin, heuristic) solve pairs it has accumulated. Accounting only.
    rhs_confirm_state::Symbol = :none
    rhs_confirm_pairs::Int64 = 0
    # Pre-solve density-callback width calibration (V2): the pinned width (0 =
    # static per-call decision retained) and the static width it was measured
    # against. Accounting only.
    callback_width_density::Int64 = 0
    callback_width_density_static::Int64 = 0
    # Measured start-and-join cost of a threaded region per width (width_cost.jl,
    # format_width_cost). Empty when no region of the solve needed them.
    width_cost_table::String = ""
end

Base.@kwdef mutable struct PolicyContext <: AbstractPolicyContext
    telemetry::PolicyTelemetry = PolicyTelemetry()
    # Per-context, not process-global, and that distinction is the whole point.
    #
    # Every field above belongs to ONE PolicyContext, and with_policy_context
    # gives each run_simulation its own (execution.jl). They were nonetheless all
    # protected by a single process-global ReentrantLock, taken on every policy
    # decision and every policy observation -- so under a thread-routed Monte
    # Carlo campaign all N concurrently running samples serialised on one lock,
    # once per RHS call each, to guard state no two of them shared.
    #
    # That was the entire residual regret of R5 against the best static route on
    # thread-routed Monte Carlo once the outer-route default was fixed. Measured
    # on independent_1sat_1hr, 64 samples, 12 threads: the ablation arm that
    # stops entering the decision/observation path at all
    # (full_smart_innermodes_off) ran -3.8% against the best static where
    # full_smart ran +22.4%, i.e. it recovered 117% of the gap, and the arm that
    # disables the adaptive policy outright recovered 142%.
    #
    # A lock per context makes the contention structural rather than incidental:
    # two samples can only contend if they genuinely share a context, which is
    # exactly when they share the state it guards.
    lock::ReentrantLock = ReentrantLock()
    # The thread budget the run's solve-width trial has set while it runs, 0 when
    # unset (see `effective_inner_thread_budget`). In the context, not a global,
    # so concurrent solves do not move each other's budget.
    solve_width_budget::Int = 0
end

const _policy_context_tls_key = :spaceagora_parallel_policy_context
const _global_policy_context = Ref{PolicyContext}(PolicyContext())
const _persistent_foreach_lock = ReentrantLock()

Base.@kwdef mutable struct _PersistentForeachPool
    workers::Int
    request_channels::Vector{Channel{Any}}
    done_channel::Channel{Any}
    run_lock::ReentrantLock = ReentrantLock()
end

# Keyed by (scope, source, first pinned thread): see _pool_pin_first_thread.
const _persistent_foreach_pools = Dict{Tuple{UInt, Symbol, Int}, _PersistentForeachPool}()
const _persistent_foreach_worker_pools = Dict{Tuple{UInt, Symbol, Int}, _PersistentForeachPool}()

# Spin-barrier pool: workers poll an atomic generation counter instead of sleeping
# on a Channel. Dispatch latency drops from ~1-5 µs (condvar wake) to ~10-50 ns
# (spin-poll check), allowing fine-grained parallelism at 32-128+ threads.
# Trade-off: workers burn CPU while spinning. Workers beyond the width of the
# latest dispatch park (see _park_spinner!); workers within it keep spinning, so
# use it for high-frequency kernels where regions follow each other closely.
mutable struct _SpinBarrierPool
    workers::Int
    # Per-worker generation: coordinator increments to signal "new work ready".
    worker_gen::Vector{Threads.Atomic{Int}}
    # Number of workers that have finished the current dispatch round.
    done_count::Threads.Atomic{Int}
    # True once the pool should stop.
    stop::Threads.Atomic{Bool}
    # Shared request payload written by coordinator before bumping generations.
    request::Base.RefValue{Any}
    # Per-worker error slot: each worker writes only its own index before
    # incrementing done_count; the coordinator reads after the barrier.
    errors::Vector{Union{Nothing, Base.CapturedException}}
    run_lock::ReentrantLock
    # Pool workers (excluding the coordinator) the latest dispatch signalled.
    # Workers with a higher index have no work and park instead of spinning.
    width::Threads.Atomic{Int}
    # Per worker: true while it sleeps on its condition. See _park_spinner!.
    parked::Vector{Threads.Atomic{Bool}}
    park_conds::Vector{Threads.Condition}
end

function _SpinBarrierPool(workers::Int)
    return _SpinBarrierPool(
        workers,
        [Threads.Atomic{Int}(0) for _ in 1:workers],
        Threads.Atomic{Int}(0),
        Threads.Atomic{Bool}(false),
        Ref{Any}(nothing),
        Union{Nothing, Base.CapturedException}[nothing for _ in 1:workers],
        ReentrantLock(),
        Threads.Atomic{Int}(workers),
        [Threads.Atomic{Bool}(false) for _ in 1:workers],
        [Threads.Condition() for _ in 1:workers],
    )
end

const _spin_barrier_pools = Dict{Tuple{UInt, Symbol}, _SpinBarrierPool}()
const _spin_barrier_lock  = ReentrantLock()
# Solves (with_policy_context scopes) running in this process right now. The spin
# barrier pins a spinner on every thread but its creator's, so it is only safe
# while one solve owns the process: see spin_barrier_allowed.
const _solves_in_flight = Threads.Atomic{Int}(0)
