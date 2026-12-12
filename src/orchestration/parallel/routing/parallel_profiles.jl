# Canonical aggregator: no behavior ownership.
module ParallelProfiles

using Dates
using TOML
import Distributed

include(joinpath(@__DIR__, "forced_plan.jl"))
include(joinpath(@__DIR__, "run_context.jl"))
include(joinpath(@__DIR__, "machine_topology.jl"))
include(joinpath(@__DIR__, "outer_route_state.jl"))
include(joinpath(@__DIR__, "outer_route_selection.jl"))

export ForcedPlan, forced_plan, with_forced_plan
export OuterSplit, outer_split, with_outer_split, flag_policy_active, with_flag_policy
export machine_topology, refresh_machine_topology!, usable_core_budget
export physical_core_count, allowed_cpus, cgroup_cpu_quota
export parallel_flag_nested
export OuterRouteFeatures, OuterRouteTuning
export outer_route_signature, default_outer_route, outer_route_candidates

end # module ParallelProfiles
