# Canonical aggregator: no behavior ownership.
module ParallelProfiles

using Dates
using TOML
import Distributed

include(joinpath(@__DIR__, "forced_plan.jl"))
include(joinpath(@__DIR__, "removed_settings.jl"))
include(joinpath(@__DIR__, "run_context.jl"))
include(joinpath(@__DIR__, "machine_topology.jl"))
include(joinpath(@__DIR__, "thread_pinning.jl"))
include(joinpath(@__DIR__, "outer_route_state.jl"))
include(joinpath(@__DIR__, "outer_route_selection.jl"))

export ForcedPlan, forced_plan, with_forced_plan, serial_plan
export OuterSplit, outer_split, with_outer_split, inside_outer_split
export machine_topology, refresh_machine_topology!, usable_core_budget
export physical_core_count, allowed_cpus, cgroup_cpu_quota
export pinnable_cores, enable_thread_pinning!, pin_worker_threads!
export warn_removed_env_once, warn_removed_setting_once
export OuterRouteFeatures, OuterRouteTuning
export outer_route_signature, default_outer_route, outer_route_candidates

end # module ParallelProfiles
