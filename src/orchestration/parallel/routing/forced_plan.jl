# Internal hook for forcing the parallel decisions of one call. Tests and
# benchmarks use it instead of per-decision environment variables because it is
# scoped to the call (and the tasks the call spawns), so it cannot leak into a
# concurrent run or be set by accident from a shell. Not part of the public API.
#
# Each decision point reads its field before its environment variable or its
# policy default; an unset field leaves that in charge. Only tasks started
# inside `with_forced_plan` see it: long-lived worker tasks created earlier see
# the unforced policy.
#
# Serial is forced as `rhs_mode=:serial, rhs_width=1` with every inner surface
# `:off`, `adaptive=false` and `trial=false` (see `serial_plan`).

using Base.ScopedValues: ScopedValue, with

const _FORCED_RHS_MODES = (:serial, :satellite_batch, :per_satellite_effector_reduce,
                           :flat_constellation_effector_queue)
const _FORCED_GRAM_ROUTES = (:serial, :pool, :process)
const _FORCED_SURFACE_MODES = (:off, :auto, :on)

Base.@kwdef struct ForcedPlan
    # A campaign plan key such as "process@w32+l4" or "threads@w8+l0+b4".
    campaign::Union{Nothing, String} = nothing
    rhs_mode::Union{Nothing, Symbol} = nothing
    # Inner thread budget, as SPACEAGORA_INNER_THREAD_BUDGET.
    rhs_width::Union{Nothing, Int} = nothing
    gram_route::Union{Nothing, Symbol} = nothing
    # false skips the RHS plan sweep; true lets it run.
    trial::Union{Nothing, Bool} = nothing
    # A pretend machine: usable cores and the memory budget in GB.
    cores::Union{Nothing, Int} = nothing
    memory_gb::Union{Nothing, Float64} = nothing
    # Thread mode (:off, :auto, :on) of each inner surface; :auto is the policy.
    density::Union{Nothing, Symbol} = nothing
    control::Union{Nothing, Symbol} = nothing
    thermal::Union{Nothing, Symbol} = nothing
    multibody::Union{Nothing, Symbol} = nothing
    effector::Union{Nothing, Symbol} = nothing
    rhs_batch::Union{Nothing, Symbol} = nothing
    # false turns the adaptive width bookkeeping and the revised (V2) routing off,
    # which is what a fixed baseline needs; unset leaves both on.
    adaptive::Union{Nothing, Bool} = nothing
    # Whether the run counts as one sample of an enclosing split.
    outer_active::Union{Nothing, Bool} = nothing
    # Inner loop scheduler (:static or :dynamic); the policy uses :static.
    scheduler::Union{Nothing, Symbol} = nothing

    function ForcedPlan(campaign, rhs_mode, rhs_width, gram_route, trial, cores, memory_gb,
                        density, control, thermal, multibody, effector, rhs_batch,
                        adaptive, outer_active, scheduler)
        rhs_mode === nothing || rhs_mode in _FORCED_RHS_MODES || throw(ArgumentError(
            "forced rhs_mode must be one of $(_FORCED_RHS_MODES); got :$(rhs_mode)"))
        gram_route === nothing || gram_route in _FORCED_GRAM_ROUTES || throw(ArgumentError(
            "forced gram_route must be one of $(_FORCED_GRAM_ROUTES); got :$(gram_route)"))
        scheduler === nothing || scheduler in (:static, :dynamic) || throw(ArgumentError(
            "forced scheduler must be :static or :dynamic; got :$(scheduler)"))
        for (name, v) in (:density => density, :control => control, :thermal => thermal,
                          :multibody => multibody, :effector => effector, :rhs_batch => rhs_batch)
            v === nothing || v in _FORCED_SURFACE_MODES || throw(ArgumentError(
                "forced $(name) mode must be one of $(_FORCED_SURFACE_MODES); got :$(v)"))
        end
        for (name, v) in (:rhs_width => rhs_width, :cores => cores, :memory_gb => memory_gb)
            v === nothing || v > 0 || throw(ArgumentError("forced $(name) must be positive; got $(v)"))
        end
        return new(campaign, rhs_mode, rhs_width, gram_route, trial, cores, memory_gb,
                   density, control, thermal, multibody, effector, rhs_batch, adaptive, outer_active, scheduler)
    end
end

# Held behind a Ref (never mutated): a plain ScopedValue{ForcedPlan} copies the
# struct to the heap on every read inside any scope, and the policy reads it on
# hot paths, ~150k times per Mars aerobraking sample (+12% allocation, trx50
# p4_mars32 warm +25%, 2026-12-13).
const _FORCED_PLAN = ScopedValue(Ref(ForcedPlan()))

@inline forced_plan()::ForcedPlan = _FORCED_PLAN[][]

"""
    with_forced_plan(f; kwargs...)

Run `f` with the fields of [`ForcedPlan`](@ref) given in `kwargs` forced.
Fields not given are unforced, even if an enclosing scope forced them.
"""
with_forced_plan(f; kwargs...) = with(f, _FORCED_PLAN => Ref(ForcedPlan(; kwargs...)))

"""
    serial_plan(; kwargs...) -> NamedTuple

The fields that make one call exactly serial whatever the thread count: the
RHS on one thread, every inner surface off, no adaptive widening and no plan
trial. `kwargs` override fields, for a baseline that differs in one of them.
"""
serial_plan(; kwargs...) = merge(
    (rhs_mode=:serial, rhs_width=1, trial=false, adaptive=false,
     density=:off, control=:off, thermal=:off, multibody=:off, effector=:off, rhs_batch=:off),
    NamedTuple(kwargs))
