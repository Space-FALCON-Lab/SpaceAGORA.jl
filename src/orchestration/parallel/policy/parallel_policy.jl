module ParallelPolicy

using Base.Threads
using TOML
import Random
using SpecialFunctions: erf
using LinearAlgebra: Symmetric
using Statistics: median
import ...RuntimeServices
import ...ParallelProfiles
using ..ConfigTypes: PolicyDecisionEnvConfig, AbstractPolicyContext

export parse_bool_env, parse_parallel_mode_env, parse_thread_threshold_env
export outer_parallel_active, effective_inner_thread_budget
export thread_policy_decision, threaded_foreach, threaded_reduce, threaded_foreach_persistent, threaded_foreach_worker_persistent, with_policy_context
export policy_context_hint, policy_v2_enabled
export threaded_foreach_worker_spin, harmonics_batch_spin_barrier_enabled, harmonics_batch_spin_barrier_mode, release_spin_barrier_pool!, spin_barrier_allowed
export auto_thread_min_budget
export snapshot_policy_decision_env
export thread_worker_count
export width_costs, record_width_cost!
export reset_policy_telemetry!, policy_telemetry_snapshot, record_policy_observation!, record_route_discard!

include(joinpath(@__DIR__, "types.jl"))
include(joinpath(@__DIR__, "context.jl"))
include(joinpath(@__DIR__, "env_config.jl"))
include(joinpath(@__DIR__, "policy_telemetry.jl"))
include(joinpath(@__DIR__, "item_work.jl"))
include(joinpath(@__DIR__, "adaptive_decision.jl"))
include(joinpath(@__DIR__, "thread_execution.jl"))
include(joinpath(@__DIR__, "width_cost.jl"))
include(joinpath(@__DIR__, "observation_tracking.jl"))
include(joinpath(@__DIR__, "timed_choice.jl"))
include(joinpath(@__DIR__, "region_site.jl"))
include(joinpath(@__DIR__, "solve_width.jl"))

include(joinpath(@__DIR__, "multibody_routing.jl"))

end # module ParallelPolicy
