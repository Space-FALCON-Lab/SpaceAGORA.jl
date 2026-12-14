# Test helpers for pinning a parallel route. A route is forced with a plan
# (`SpaceAGORA.ParallelProfiles.with_forced_plan`), never with an environment
# variable; these cover the cases that also need ordinary variables set.

const _PLAN_MODE_FIELDS = Dict(
    "SPACEAGORA_DENSITY_CALLBACK_PARALLEL" => :density, "SPACEAGORA_CONTROL_CALLBACK_PARALLEL" => :control,
    "SPACEAGORA_THERMAL_CALLBACK_PARALLEL" => :thermal, "SPACEAGORA_MULTIBODY_PARALLEL" => :multibody,
    "SPACEAGORA_EFFECTOR_PARALLEL" => :effector, "SPACEAGORA_RHS_BATCH_PARALLEL" => :rhs_batch)

const _PLAN_RHS_MODES = Dict(
    "serial" => :serial, "satellite" => :satellite_batch, "satellite_batch" => :satellite_batch,
    "per_satellite" => :per_satellite_effector_reduce, "flat" => :flat_constellation_effector_queue)

"The forced-plan `rhs_mode` for a test's mode name; `\"auto\"` leaves the policy in charge."
plan_rhs_mode(name::AbstractString) = name in ("auto", "") ? nothing : _PLAN_RHS_MODES[name]

# Variables that no longer exist and are ignored if set. A pair naming one is
# dropped; the settings that have a forced-plan field become that field.
const _PLAN_DROPPED_ENV = Set([
    "SPACEAGORA_PARALLEL_PROFILE", "SPACEAGORA_PARALLEL_POLICY_ADAPTIVE", "SPACEAGORA_PARALLEL_POLICY_V2",
    "SPACEAGORA_PARALLEL_POLICY_INNER_SCHEDULER", "SPACEAGORA_PARALLEL_MIXED_DISPATCH",
    "SPACEAGORA_OUTER_PARALLEL_ACTIVE", "SPACEAGORA_PERF_PARALLEL_BACKEND", "SPACEAGORA_PERF_OUTER_ROUTE_ADAPTIVE",
    "SPACEAGORA_RHS_EXECUTION_MODE", "SPACEAGORA_PREDICTIVE_FORCE_PLAN",
    "SPACEAGORA_PARALLEL_POLICY_STATE_PATH", "SPACEAGORA_PARALLEL_POLICY_STATE_PERSIST"])

function _plan_from_pair!(plan::Dict{Symbol, Any}, name::String, value)
    value === nothing && return
    v = lowercase(string(value))
    if haskey(_PLAN_MODE_FIELDS, name)
        plan[_PLAN_MODE_FIELDS[name]] = Symbol(v in ("serial", "0", "false") ? "off" : v in ("parallel", "thread", "threads", "1", "true") ? "on" : v)
    elseif name == "SPACEAGORA_RHS_EXECUTION_MODE"
        mode = plan_rhs_mode(v)
        mode === nothing || (plan[:rhs_mode] = mode)
    elseif name == "SPACEAGORA_OUTER_PARALLEL_ACTIVE"
        plan[:outer_active] = v in ("1", "true", "yes", "on")
    elseif name in ("SPACEAGORA_PARALLEL_POLICY_ADAPTIVE", "SPACEAGORA_PARALLEL_POLICY_V2")
        v in ("0", "false", "no", "off") && (plan[:adaptive] = false)
    elseif name == "SPACEAGORA_PARALLEL_POLICY_INNER_SCHEDULER"
        v in ("static", "dynamic") && (plan[:scheduler] = Symbol(v))
    elseif name == "SPACEAGORA_PARALLEL_PROFILE"
        v in ("r0", "serial") && merge!(plan, Dict{Symbol, Any}(pairs(SpaceAGORA.ParallelProfiles.serial_plan())))
    elseif name == "SPACEAGORA_PREDICTIVE_FORCE_PLAN"
        isempty(v) || (plan[:campaign] = String(value))
    end
end

"""
    withenv_plan(f, envpairs...; plan...)

Run `f` under `withenv` and a forced plan (fields of
`SpaceAGORA.ParallelProfiles.ForcedPlan`). An env pair that names a removed
parallelism variable is not set: the variable is ignored, and where it had a
forced-plan field the pair becomes that field, so a table of old-style pairs can
be passed as it is. Explicit `plan` fields win.
"""
function withenv_plan(f, envpairs...; plan...)
    fields = Dict{Symbol, Any}()
    kept = Pair{String, Union{Nothing, String}}[]
    for pair in Iterators.flatten(p isa Pair ? (p,) : p for p in envpairs)
        name = String(first(pair))
        if name in _PLAN_DROPPED_ENV || haskey(_PLAN_MODE_FIELDS, name)
            _plan_from_pair!(fields, name, last(pair))
        else
            push!(kept, name => (last(pair) === nothing ? nothing : string(last(pair))))
        end
    end
    merge!(fields, Dict{Symbol, Any}(plan))
    return withenv(kept...) do
        SpaceAGORA.ParallelProfiles.with_forced_plan(f; fields...)
    end
end
