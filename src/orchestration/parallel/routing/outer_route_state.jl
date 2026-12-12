"""
    OuterRouteFeatures

Feature vector describing a simulation workload for outer parallel-route
selection.
"""
Base.@kwdef struct OuterRouteFeatures
    category::String = "deterministic"
    n_sats::Int = 1
    n_links::Int = 1
    max_links_per_sat::Int = 1
    mission_time_s::Float64 = 0.0
    has_nbody::Bool = false
    has_srp::Bool = false
    harmonics_degree::Int = 0
    has_control::Bool = false
    orientation_on::Bool = false
    density_family::String = "unknown"
    solver_mode::String = "auto"
    dt_max_orbit_s::Float64 = 0.0
    control_rate_s::Float64 = 0.0
    guidance_rate_s::Float64 = 0.0
    navigation_rate_s::Float64 = 0.0
    gram_surrogate_enabled::Bool = false
    gram_static_grid_enabled::Bool = false
    control_effector_count::Int = 0
    thermal_enabled::Bool = false
    dynamic_effector_count::Int = 0
    effector_cost_class::String = "unknown"
    montecarlo_samples::Int = 0
end

"""
    OuterRouteTuning

Tunable thresholds for outer parallel-route policy.
"""
Base.@kwdef struct OuterRouteTuning
    inner_sat_threshold::Int = 8
    inner_link_threshold::Int = 12
    outer_light_sat_threshold::Int = 2
    outer_light_link_threshold::Int = 4
    outer_light_mission_threshold_s::Float64 = 14_400.0
    spice_constellation_process_enabled::Bool = true
    spice_constellation_min_sats::Int = 4
    mc_process_min_samples::Int = 16
    mc_process_min_mission_s::Float64 = 3600.0
    # Process workers run --threads=1 each and don't share the coordinator's
    # thread pool, so they are capped by physical parallelism rather than by
    # Threads.nthreads() like the thread route.
    #
    # `usable_core_budget()`, not `Sys.CPU_THREADS`. The latter counts SMT
    # siblings, ignores an affinity mask and ignores a cgroup quota, so on the
    # 12-physical/24-logical reference box this default was twice the useful
    # width -- and every workload measured there regressed from 16 to 24
    # threads. Under `taskset -c 0-3` it claimed 24 where four cores were
    # available, and in a container it claims the host's count while the process
    # is throttled to a fraction of it.
    #
    # This CHANGES ROUTING DECISIONS on any SMT or constrained machine, which is
    # the point of the change rather than a side effect of it: numbers measured
    # against the previous default describe a configuration that was asking for
    # more parallelism than the machine could deliver.
    # Pool workers already alive when this tuning was built. Their memory is
    # spent; the memory-aware caps charge them only their workload term. The
    # campaign runner sets it from its pool (_campaign_route_tuning). Declared
    # before process_max_workers, whose default reads it.
    process_workers_resident::Int = 0
    process_max_workers::Int = _outer_process_worker_cap(process_workers_resident)
    # V2: the process route is sized by memory as well as cores. Each worker is
    # priced at this process's resident set (never under 1.5 GB) plus native
    # GRAM's per-spacecraft footprint, against the memory budget less what this
    # process already holds; fewer than two affordable workers means the
    # process route is not offered at all. See machine_topology.jl (Memory).
    memory_aware::Bool = outer_route_policy_v2()
    # Threads the campaign's thread route can split across. The Monte Carlo
    # default compares it against process_max_workers (see
    # _priority_outer_route_montecarlo). Fixed for the life of the process.
    outer_thread_budget::Int = Base.Threads.nthreads()
    # Route a Monte Carlo campaign to whichever outer axis has more cores.
    # Follows SPACEAGORA_PARALLEL_POLICY_V2; off keeps the shipped threads
    # default.
    mc_route_by_core_budget::Bool = outer_route_policy_v2()
    # Full collection on the coordinator before a campaign is dispatched.
    # Follows SPACEAGORA_PARALLEL_POLICY_V2. See _run_campaign_with_route_env.
    gc_before_dispatch::Bool = outer_route_policy_v2()
    # Process route fills the coordinator's spare threads with samples too
    # (mixed_local_slots). V2 only.
    mixed_dispatch::Bool = outer_route_mixed_dispatch()
    trace::Bool = false
end

# Routing-layer read of SPACEAGORA_PARALLEL_POLICY_V2. ParallelProfiles is
# assembled before ParallelPolicy, so it cannot borrow policy_v2_enabled. Read once per
# OuterRouteTuning construction, i.e. once per campaign, never on a hot path.
@inline function outer_route_policy_v2()::Bool
    flag_policy_active() && return true
    raw = lowercase(strip(get(ENV, "SPACEAGORA_PARALLEL_POLICY_V2", "0")))
    return raw in ("1", "true", "yes", "on")
end

# Process workers the campaign pool may use.
#
# `usable_core_budget()` as shipped. Under SPACEAGORA_PARALLEL_POLICY_V2 also
# capped by SPACEAGORA_PERF_PROCS when it is set: that variable is how the
# benchmark harness (and the HPC launch scripts) state how many worker
# processes a run was given, and a router that ignores it sizes the pool from
# the whole machine. On the B13 budget grid the runtime would have spawned
# twelve workers at a point whose budget was two, and the core-budget default
# below would then have compared twelve against six threads and chosen wrong.
# V2: the process route also runs samples on the coordinator's spare threads
# (ParallelProfiles.mixed_local_slots). SPACEAGORA_PARALLEL_MIXED_DISPATCH=0
# turns that off for attribution runs; it is never on outside V2.
@inline function outer_route_mixed_dispatch()::Bool
    outer_route_policy_v2() || return false
    raw = lowercase(strip(get(ENV, "SPACEAGORA_PARALLEL_MIXED_DISPATCH", "1")))
    return raw in ("1", "true", "yes", "on")
end

@inline function _outer_process_worker_cap(resident::Int = 0)::Int
    cap = usable_core_budget()
    outer_route_policy_v2() || return cap
    # Memory binds here too, at the coordinator's footprint before any workload
    # is built; effective_process_workers re-checks per workload. `resident`
    # pool workers are already paid for (memory_worker_cap).
    cap = max(1, min(cap, memory_worker_cap(resident=resident)))
    raw = strip(get(ENV, "SPACEAGORA_PERF_PROCS", ""))
    isempty(raw) && return cap
    v = tryparse(Int, raw)
    (v === nothing || v <= 0) && return cap
    return max(1, min(cap, v))
end
