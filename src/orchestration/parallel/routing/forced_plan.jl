# Internal hook for forcing the parallel decisions of one call. Tests and
# benchmarks use it instead of per-decision environment variables because it is
# scoped to the call (and the tasks the call spawns), so it cannot leak into a
# concurrent run or be set by accident from a shell. Not part of the public API.
#
# Each decision point reads its field before its environment variable; an
# unset field leaves the environment variable in charge, so existing scripts
# behave as before. Only tasks started inside `with_forced_plan` see it:
# long-lived worker tasks created earlier read the environment as always.

using Base.ScopedValues: ScopedValue, with

const _FORCED_RHS_MODES = (:serial, :satellite_batch, :per_satellite_effector_reduce,
                           :flat_constellation_effector_queue)
const _FORCED_GRAM_ROUTES = (:serial, :pool, :process)

Base.@kwdef struct ForcedPlan
    # A predictive_plan_key such as "process@w32+l4" or "threads@w8+l0+b4".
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

    function ForcedPlan(campaign, rhs_mode, rhs_width, gram_route, trial, cores, memory_gb)
        rhs_mode === nothing || rhs_mode in _FORCED_RHS_MODES || throw(ArgumentError(
            "forced rhs_mode must be one of $(_FORCED_RHS_MODES); got :$(rhs_mode)"))
        gram_route === nothing || gram_route in _FORCED_GRAM_ROUTES || throw(ArgumentError(
            "forced gram_route must be one of $(_FORCED_GRAM_ROUTES); got :$(gram_route)"))
        for (name, v) in (:rhs_width => rhs_width, :cores => cores, :memory_gb => memory_gb)
            v === nothing || v > 0 || throw(ArgumentError("forced $(name) must be positive; got $(v)"))
        end
        return new(campaign, rhs_mode, rhs_width, gram_route, trial, cores, memory_gb)
    end
end

const _FORCED_PLAN = ScopedValue(ForcedPlan())

@inline forced_plan()::ForcedPlan = _FORCED_PLAN[]

"""
    with_forced_plan(f; kwargs...)

Run `f` with the fields of [`ForcedPlan`](@ref) given in `kwargs` forced.
Fields not given are unforced, even if an enclosing scope forced them.
"""
with_forced_plan(f; kwargs...) = with(f, _FORCED_PLAN => ForcedPlan(; kwargs...))
