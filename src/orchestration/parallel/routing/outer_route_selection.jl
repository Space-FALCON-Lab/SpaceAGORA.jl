@inline function _threads_or_none(threads_available::Bool)::Symbol
    return threads_available ? :threads : :none
end

@inline function _route_sat_bucket(n_sats::Int)::String
    if n_sats <= 1
        return "1"
    elseif n_sats <= 2
        return "2"
    elseif n_sats <= 4
        return "3_4"
    end
    return "5p"
end

@inline function _route_link_bucket(n_links::Int)::String
    if n_links <= 1
        return "1"
    elseif n_links <= 4
        return "2_4"
    elseif n_links <= 8
        return "5_8"
    end
    return "9p"
end

@inline function _route_max_link_bucket(n_links::Int)::String
    if n_links <= 1
        return "1"
    elseif n_links <= 2
        return "2"
    elseif n_links <= 4
        return "3_4"
    elseif n_links <= 8
        return "5_8"
    end
    return "9p"
end

@inline function _route_mission_bucket(mission_time_s::Float64)::String
    if mission_time_s <= 1800.0
        return "short"
    elseif mission_time_s <= 7200.0
        return "medium"
    end
    return "long"
end

@inline function _route_harmonics_bucket(L::Int)::String
    if L <= 0
        return "0"
    elseif L <= 10
        return "1_10"
    elseif L <= 20
        return "11_20"
    end
    return "21p"
end

@inline function _route_density_bucket(family::AbstractString)::String
    token = lowercase(strip(String(family)))
    if token in ("none", "vacuum", "noatmosphere")
        return "none"
    elseif token in ("gram_point", "gram")
        return "gram_pt"
    elseif token in ("gram_surrogate", "gram_offline_surrogate")
        return "gram_srg"
    elseif token in ("exponential", "exp")
        return "exp"
    elseif token in ("polynomialfit", "polyfit", "poly")
        return "poly"
    elseif token in ("nrlmsise00", "nrl")
        return "nrl"
    elseif isempty(token)
        return "unknown"
    end
    return replace(token, "|" => "_")
end

@inline function _route_solver_bucket(mode::AbstractString)::String
    token = lowercase(strip(String(mode)))
    if token in ("auto", "auto_stiff", "autostiff")
        return "auto"
    elseif token in ("rodas5p", "rodas")
        return "rodas"
    elseif token in ("tsit5",)
        return "tsit5"
    elseif startswith(token, "split_imex")
        return "split"
    elseif token in ("multirate",)
        return "mrate"
    elseif isempty(token)
        return "auto"
    end
    return replace(token, "|" => "_")
end

@inline function _route_interval_bucket(interval_s::Float64)::String
    if !isfinite(interval_s) || interval_s <= 0.0
        return "na"
    elseif interval_s <= 0.2
        return "ultra"
    elseif interval_s <= 1.0
        return "fast"
    elseif interval_s <= 10.0
        return "med"
    end
    return "slow"
end

@inline function _route_count_bucket(v::Int)::String
    if v <= 0
        return "0"
    elseif v == 1
        return "1"
    elseif v <= 3
        return "2_3"
    elseif v <= 6
        return "4_6"
    end
    return "7p"
end

@inline function _route_effector_cost_bucket(raw::AbstractString)::String
    token = lowercase(strip(String(raw)))
    if token in ("light", "medium", "heavy")
        return token
    elseif isempty(token)
        return "unknown"
    end
    return replace(token, "|" => "_")
end

"""
    outer_route_signature(features) -> String

Return the canonical routing signature used to bucket simulation workloads for
outer-route policy and feedback.
"""
@inline function outer_route_signature(f::OuterRouteFeatures)::String
    return join((
        "cat=$(f.category)",
        "sat=$(_route_sat_bucket(f.n_sats))",
        "links=$(_route_link_bucket(f.n_links))",
        "maxlinks=$(_route_max_link_bucket(f.max_links_per_sat))",
        "mission=$(_route_mission_bucket(f.mission_time_s))",
        "nbody=$(f.has_nbody ? "1" : "0")",
        "srp=$(f.has_srp ? "1" : "0")",
        "harm=$(_route_harmonics_bucket(f.harmonics_degree))",
        "ctrl=$(f.has_control ? "1" : "0")",
        "orient=$(f.orientation_on ? "1" : "0")",
        "dens=$(_route_density_bucket(f.density_family))",
        "solver=$(_route_solver_bucket(f.solver_mode))",
        "dt=$(_route_interval_bucket(f.dt_max_orbit_s))",
        "ctrl_rate=$(_route_interval_bucket(f.control_rate_s))",
        "guid_rate=$(_route_interval_bucket(f.guidance_rate_s))",
        "nav_rate=$(_route_interval_bucket(f.navigation_rate_s))",
        "gram_srg=$(f.gram_surrogate_enabled ? "1" : "0")",
        "gram_grid=$(f.gram_static_grid_enabled ? "1" : "0")",
        "ctrl_eff=$(_route_count_bucket(f.control_effector_count))",
        "thermal=$(f.thermal_enabled ? "1" : "0")",
        "eff_cnt=$(_route_count_bucket(f.dynamic_effector_count))",
        "eff_cost=$(_route_effector_cost_bucket(f.effector_cost_class))"
    ), "|")
end

@inline function _feature_is_lightweight(f::OuterRouteFeatures, t::OuterRouteTuning)::Bool
    return f.n_sats <= t.outer_light_sat_threshold &&
        f.n_links <= t.outer_light_link_threshold &&
        f.mission_time_s <= t.outer_light_mission_threshold_s &&
        !f.has_nbody &&
        !f.has_control &&
        !f.orientation_on &&
        f.harmonics_degree == 0
end

@inline function _is_native_gram_point_density(f::OuterRouteFeatures)::Bool
    return _route_density_bucket(f.density_family) == "gram_pt" &&
        !f.gram_surrogate_enabled &&
        !f.gram_static_grid_enabled
end

# Native GRAM whose calls serialize on one lock: threads cannot scale, so the
# process route is forced. Memory charges use _is_native_gram_point_density
# instead, since native GRAM costs memory whether or not it is lock-bound.
@inline _native_gram_lock_bound(f::OuterRouteFeatures)::Bool =
    _is_native_gram_point_density(f) && f.gram_lock_bound

"""
    effective_process_workers(features, tuning) -> Int

Workers the process route may actually use for this workload: the tuning cap,
and under memory-aware routing (V2) no more than fit in memory beside this
process, with native GRAM's per-spacecraft footprint added to each worker's
estimate. `0` or `1` means the route is not worth offering.
"""
function effective_process_workers(f::OuterRouteFeatures, t::OuterRouteTuning)::Int
    return min(t.process_max_workers, process_memory_cap(f, t))
end

# Worker processes that fit in memory, apart from the tuning's own cap; no bound
# when the tuning is not memory-aware.
function process_memory_cap(f::OuterRouteFeatures, t::OuterRouteTuning)::Int
    t.memory_aware || return typemax(Int)
    extra = _is_native_gram_point_density(f) ? native_gram_worker_extra_bytes(f.n_sats) : 0
    return memory_worker_cap(extra_per_worker=extra, resident=t.process_workers_resident)
end

@inline function _process_route_fits(f::OuterRouteFeatures, t::OuterRouteTuning)::Bool
    return !t.memory_aware || effective_process_workers(f, t) >= 2
end

"""
    mixed_local_slots(features, tuning, workers; slots_per_worker=1) -> Int

Samples the coordinator runs on its own threads beside `workers` pool
processes when the process route is taken (V2, `tuning.mixed_dispatch`).

Pool workers start with `--threads=1` and run one sample each, so at a split
of W workers on a T-thread coordinator the process route alone uses W cores
and the threads route alone uses T: on a 12-core box the (2 workers, 6
threads) split leaves either 10 or 6 cores idle, and the B15 nested-campaign
axis measured the two static routes at 5.85 s and 4.05 s there for eight
16-spacecraft samples that fit in one round at 8 slots. Filling the remainder
from the coordinator gives W + L slots with

    L = min(T - 1, usable_cores - W)

Thread 1 is kept free for the `@async` feeders that keep the workers
supplied: they are sticky to it, and a compute-bound sample there starves
them because run_simulation rarely yields. The sum never exceeds the usable
core budget, so a (12, 1) split stays pure process and a (1, 12) split is
already threads (one worker withdraws the route).

A hybrid pool runs `slots_per_worker` samples in each worker, so the cores it
uses are `workers * slots_per_worker`. Its memory is charged as `workers`
processes (the package footprint is paid once per process) plus one working set
for each sample beyond a process's first; counting every slot as a process
would charge the footprint of 56 processes for 7 and leave no local slot.

Lock-bound native GRAM point density gets at most one local slot; under memory-aware routing the local working sets are charged
against the budget (`memory_local_slot_cap`).
"""
function mixed_local_slots(f::OuterRouteFeatures, t::OuterRouteTuning, workers::Int;
                           slots_per_worker::Int=1)::Int
    t.mixed_dispatch || return 0
    workers >= 1 || return 0
    nthreads = Base.Threads.nthreads()
    nthreads > 1 || return 0
    slots = min(nthreads - 1, usable_core_budget() - workers * slots_per_worker)
    slots <= 0 && return 0
    _native_gram_lock_bound(f) && (slots = min(slots, 1))
    if t.memory_aware
        extra = _is_native_gram_point_density(f) ? native_gram_worker_extra_bytes(f.n_sats) : 0
        slots = min(slots, memory_local_slot_cap(workers; extra_per_worker=extra,
                                                 resident=t.process_workers_resident) -
                           workers * (slots_per_worker - 1))
    end
    return max(0, slots)
end

"""
    mixed_capacity(features, tuning) -> Int

Concurrent samples the process route can run: its affordable workers plus the
coordinator slots beside them. Equals `effective_process_workers` when mixed
dispatch is off, so the shipped rule is unchanged.
"""
function mixed_capacity(f::OuterRouteFeatures, t::OuterRouteTuning)::Int
    w = effective_process_workers(f, t)
    return w + mixed_local_slots(f, t, w)
end

"""
    mc_route_rounds(features, tuning) -> Union{Nothing, NamedTuple}

Rounds a Monte Carlo campaign needs on each parallel route under mixed
dispatch: `process` over the pool plus the coordinator's local slots
(`mixed_capacity`), `threads` over the thread budget, with the two capacities
as `cap` and `budget`. `nothing` when mixed dispatch is off or the campaign has
no samples, in which case the V2 rule compares the raw capacities.
"""
function mc_route_rounds(f::OuterRouteFeatures, t::OuterRouteTuning)
    (t.mixed_dispatch && f.montecarlo_samples > 0) || return nothing
    cap = mixed_capacity(f, t)
    budget = max(1, t.outer_thread_budget)
    n = f.montecarlo_samples
    return (process = cld(n, cap), threads = cld(n, budget), cap = cap, budget = budget)
end

@inline function _feature_heavy_for_process(f::OuterRouteFeatures, t::OuterRouteTuning)::Bool
    if _native_gram_lock_bound(f)
        # Native GRAM point calls are lock-limited; prefer outer process isolation.
        return true
    end
    if _feature_is_lightweight(f, t)
        return false
    end
    return f.has_nbody || f.harmonics_degree >= 20 || f.mission_time_s > t.outer_light_mission_threshold_s
end

# Whether a Monte Carlo campaign is big enough that the process route is worth
# EXPLORING. Deliberately not the same question as whether it should be the
# default -- see _priority_outer_route_montecarlo.
@inline function _mc_process_worth_exploring(f::OuterRouteFeatures, t::OuterRouteTuning)::Bool
    return f.montecarlo_samples >= t.mc_process_min_samples ||
        f.mission_time_s >= t.mc_process_min_mission_s
end

@inline function _priority_outer_route_montecarlo(
    f::OuterRouteFeatures,
    t::OuterRouteTuning;
    machine_class::Symbol,
    threads_available::Bool,
    parallel_enabled::Bool
)::Symbol
    if !parallel_enabled
        return :none
    end
    if f.montecarlo_samples <= 1
        return :none
    end
    # Threads, not process, and this is a measured reversal.
    #
    # This returned :process whenever the machine was medium/large AND either the
    # sample count cleared mc_process_min_samples (16) or the mission cleared
    # mc_process_min_mission_s (3600 s). Neither term is a proxy for PER-SAMPLE
    # COMPUTE, which is the only thing that decides whether a sample is worth
    # shipping to another process:
    #
    #   - Sample count measures total work AND total dispatch overhead. It rises
    #     on both sides of the comparison, so it cannot discriminate.
    #   - mission_time_s is SIMULATED seconds. A one-satellite, one-hour arc is
    #     3600 by this measure and 72 ms of actual compute.
    #
    # The result was that essentially every Monte Carlo campaign of 16+ samples
    # took the process route, and the process route lost every time. Measured at
    # 64 samples, 12 threads, median of 3 post-warm-up repeats, process against
    # threads:
    #
    #     montecarlo_multi_sat          0.038 s/sample   2.45x SLOWER
    #     independent_1sat_1hr          0.072 s/sample   2.90x SLOWER
    #     montecarlo_high_accuracy      0.072 s/sample   1.46x SLOWER
    #     montecarlo_mars_aerobraking   0.259 s/sample   1.41x SLOWER
    #     montecarlo_heavy_aerobraking  3.179 s/sample   1.69x SLOWER
    #
    # There is no crossover in that range. Even at 3.18 s of compute per sample
    # -- two orders of magnitude above the cheapest case -- Distributed's
    # per-campaign worker startup and per-sample serialisation still cost more
    # than they save. So there is no threshold on per-sample cost that would have
    # rescued the old rule either; the rule's premise was wrong, not its constants.
    #
    # Against the best static route this was worth +33% to +201% on every Monte
    # Carlo case in the paper's catalog, and the inner-axis ablations
    # (full_smart_nocalib / _noinner / _nopolicy / _innermodes_off / _nohints)
    # recovered none of it, which is what localised the cost here.
    #
    # Lock-bound native GRAM is unaffected: _native_gram_lock_bound short-circuits
    # to the process route in both default_outer_route and outer_route_candidates
    # BEFORE this function is consulted, because there the process route is the
    # only one that scales rather than a performance choice.
    #
    # Process stays in the CANDIDATE set (outer_route_candidates), so the bandit
    # can still discover it on a machine or workload where it wins -- it simply
    # has to earn the choice from measured feedback instead of being assumed.
    # This mirrors the no-regret floor on the inner axis: the heuristic's answer
    # is the default, and calibration may displace it only on evidence.
    #
    # WITH NO WORKER THREADS the comparison above does not apply and the answer
    # inverts. Everything measured against the process route measured it against
    # THREADS, and threads won every time. With one Julia thread there are no
    # threads to lose to: the comparison is process against serial, and a Monte
    # Carlo campaign is a set of independent samples, so the process pool is the
    # only parallelism available at all.
    #
    # Falling through to _threads_or_none returned :none here, which is fully
    # serial, and it was the single worst result in the benchmark set. At one
    # thread, 64 samples, the fastest fixed route is outer processes (R1_b) on
    # every Monte Carlo case measured, and both adaptive profiles trailed it by
    # most of a factor of two:
    #
    #     montecarlo_multi_sat        R1_b 0.316 s   R4 +89.0%   R5 +67.0%
    #     montecarlo_high_accuracy    R1_b 0.572 s   R4 +73.4%   R5 +77.5%
    #     montecarlo_mars_aerobraking R1_b 2.115 s   R4 +88.8%   R5 +86.6%
    #
    # The affordability and machine-class conditions are the same ones
    # outer_route_candidates uses to enumerate the process arm, so the default
    # can never name a route the selector did not offer.
    # V2 drops the machine-class gate. The class thresholds (12 usable cores
    # for :medium, 24 for :large) were a proxy for "has enough cores for a
    # process pool to be worth it", and the core-budget comparison below asks
    # that question directly. Left in, the gate kept an 8- or 11-core laptop
    # on threads even with a worker pool as wide as its thread budget, which
    # is exactly the configuration the B13 rows show the process route
    # winning. _mc_process_worth_exploring still applies: a campaign too small
    # to amortise a dispatch round stays on threads on any machine.
    class_ok = machine_class in (:large, :medium) || t.mc_route_by_core_budget
    process_affordable = class_ok && _mc_process_worth_exploring(f, t) && _process_route_fits(f, t)
    if !threads_available
        return process_affordable ? :process : :none
    end
    # V2: give the outer axis to whichever route has more cores.
    #
    # The measurement behind the threads default above was taken with the
    # Distributed pool provisioned inside the timed window. The pool is now
    # persistent and warmed before the clock, and the 2026-09-02 paper run at
    # commit 3be5b0ec shows the opposite sign wherever the process route has at
    # least as many workers as the thread route has threads -- and only there:
    #
    #     montecarlo_heavy_aerobraking, 64 samples, 12 physical cores
    #     (threads, workers)   pinned threads   pinned process
    #     (12, 1)                  10.2 s          59.2 s
    #     ( 6, 2)                  13.9 s          31.5 s
    #     ( 4, 3)                  19.3 s          20.8 s
    #     ( 3, 4)                  24.1 s          16.2 s
    #     ( 2, 6)                  34.7 s          11.9 s
    #     ( 1,12)                  57.5 s           7.4 s
    #     independent_1sat_1hr, 256 samples
    #     (12,12)                   1.65 s          1.01 s
    #     ( 8,12)                   1.88 s          1.03 s
    #
    # Comparing worker count against thread count reproduces every row. The
    # shipped default chose threads on all of them and lost by up to 2.9x on
    # the wide-pool points. The since-deleted route bandit could not rescue it:
    # its proven-route guard stopped once threads beat serial, before process
    # was ever tried.
    # The worker count compared is the one memory allows, not the core cap.
    # The comparison is of concurrent samples, not of process workers: with
    # mixed dispatch the process route also fills the coordinator's spare
    # threads, so W workers + L local slots against the T-thread budget. Off
    # mixed dispatch, mixed_capacity is effective_process_workers as before.
    if t.mc_route_by_core_budget && process_affordable
        rounds = mc_route_rounds(f, t)
        if rounds !== nothing
            # A campaign of n samples finishes in cld(n, slots) rounds on
            # either route. Fewer rounds wins outright. At equal rounds the
            # routes differ by per-sample terms whose sign depends on the
            # machine (a pool sample skips the coordinator's shared heap, a
            # thread sample contends with T-1 siblings; a pool dispatch costs
            # a round trip), so the tie is not decided here: the pool is the
            # bounded-downside default. (A since-deleted bandit used to
            # measure the other arm once.)
            return rounds.process <= rounds.threads ? :process : :threads
        end
        mixed_capacity(f, t) >= max(1, t.outer_thread_budget) && return :process
    end
    return :threads
end

"""
    default_outer_route(features; kwargs...) -> Symbol

Choose the default outer parallel route for a workload.
"""
function default_outer_route(
    f::OuterRouteFeatures;
    tuning::OuterRouteTuning=OuterRouteTuning(),
    machine_class::Symbol=:small,
    threads_available::Bool=true,
    parallel_enabled::Bool=true
)::Symbol
    if !parallel_enabled
        return :none
    end

    if _native_gram_lock_bound(f)
        return :process
    end

    if lowercase(strip(f.category)) == "montecarlo"
        return _priority_outer_route_montecarlo(
            f,
            tuning;
            machine_class=machine_class,
            threads_available=threads_available,
            parallel_enabled=parallel_enabled
        )
    end

    if _feature_is_lightweight(f, tuning)
        return :none
    end

    if f.n_sats >= tuning.inner_sat_threshold || f.n_links >= tuning.inner_link_threshold
        return :none
    end

    if tuning.spice_constellation_process_enabled &&
       f.n_sats >= tuning.spice_constellation_min_sats &&
       (f.has_nbody || f.has_srp)
        return machine_class in (:large, :medium) ? :process : _threads_or_none(threads_available)
    end

    if lowercase(strip(f.category)) == "satellite_scaling" && f.n_sats >= 4
        return _threads_or_none(threads_available)
    end

    if f.has_nbody || f.harmonics_degree >= 20
        return machine_class in (:large, :medium) ? :process : _threads_or_none(threads_available)
    end

    if machine_class in (:large, :medium)
        return :process
    end
    return _threads_or_none(threads_available)
end

"""
    outer_route_candidates(features; kwargs...) -> Vector{Symbol}

Return the feasible outer parallel routes for a workload under the current
tuning and machine assumptions.
"""
function outer_route_candidates(
    f::OuterRouteFeatures;
    tuning::OuterRouteTuning=OuterRouteTuning(),
    machine_class::Symbol=:small,
    threads_available::Bool=true,
    parallel_enabled::Bool=true
)::Vector{Symbol}
    if !parallel_enabled
        return Symbol[:none]
    end
    if _native_gram_lock_bound(f)
        return Symbol[:none, :process]
    end

    candidates = Symbol[:none]
    if threads_available
        push!(candidates, :threads)
    end
    # Candidacy is a weaker test than default-ness, and for Monte Carlo the two
    # are now different questions. _priority_outer_route_montecarlo no longer
    # returns :process (see its comment), so deriving candidacy from it would
    # drop the process route out of the bandit's arm set entirely and make the
    # reversal permanent and undiscoverable. Enumerate it here whenever the
    # campaign is large enough for the exploration to be affordable, and let
    # measured feedback decide.
    allow_process = if lowercase(strip(f.category)) == "montecarlo"
        f.montecarlo_samples > 1 &&
            (machine_class in (:large, :medium) || tuning.mc_route_by_core_budget) &&
            _mc_process_worth_exploring(f, tuning) &&
            _process_route_fits(f, tuning)
    else
        _feature_heavy_for_process(f, tuning) && _process_route_fits(f, tuning)
    end
    if allow_process
        push!(candidates, :process)
    end
    return unique(candidates)
end
