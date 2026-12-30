using Test
using SpaceAGORA

include(joinpath(@__DIR__, "..", "..", "helpers", "withenv_plan.jl"))
# SPACEAGORA_PARALLEL_POLICY_V2 / profile R7: the revised inner-policy and
# outer-route behaviours, each asserted against the shipped behaviour it
# replaces so the switch is demonstrably the only difference.

const PP = SpaceAGORA.SimulationModel.ParallelPolicy
const PPr = SpaceAGORA.ParallelProfiles
const SCamp = SpaceAGORA.SimulationCampaigns

function _v2_feat(; samples = 64)
    return SCamp.campaign_route_features(
        samples = samples, n_sats = 1,
        density_family = "exponential", mission_time_s = 3600.0,
    )
end

@testset "The policy is on by default and a forced plan turns it off" begin
    @test PP.policy_v2_enabled() && PP.adaptive_policy_enabled()
    @test PP.snapshot_policy_decision_env().policy_v2
    @test PPr.OuterRouteTuning().mc_route_by_core_budget
    withenv("SPACEAGORA_PARALLEL_POLICY_V2" => "0") do   # removed variable: ignored
        @test PP.policy_v2_enabled()
    end
    PPr.with_forced_plan(adaptive = false) do
        @test !PP.policy_v2_enabled() && !PP.adaptive_policy_enabled()
        @test !PP.snapshot_policy_decision_env().policy_v2
        @test !PPr.OuterRouteTuning().mc_route_by_core_budget
    end
end

@testset "Observations from worker tasks reach the scoped context when told where it is" begin
    env = PP.snapshot_policy_decision_env()
    PP.with_policy_context() do
        scoped = PP._active_policy_context()
        # Task-local storage does not cross task boundaries: a spawned task sees
        # the global context, not this one. This is the mechanism behind the
        # misrouted per-satellite observations.
        @test fetch(Threads.@spawn PP._active_policy_context()) !== scoped

        fetch(Threads.@spawn PP.record_policy_observation!(
            :v2_ctx_explicit; mode = :auto, num_items = 4, use_threads = false,
            elapsed_ns = 5_000, env = env, ctx = scoped))
        @test scoped.telemetry.observations_total == 1
        @test scoped.telemetry.last_elapsed_ns == 5_000

        fetch(Threads.@spawn PP.record_policy_observation!(
            :v2_ctx_implicit; mode = :auto, num_items = 4, use_threads = false,
            elapsed_ns = 5_000, env = env))
        @test scoped.telemetry.observations_total == 1

        # The buffer-side accessor: nothing without buffers, the context with.
        @test PP.policy_context_hint(nothing) === nothing
        @test PP.policy_context_hint((shared_buffers = (x = 1,),)) === nothing
        buffers = (policy_context = Ref{Union{Nothing, PP.AbstractPolicyContext}}(scoped),)
        @test PP.policy_context_hint((shared_buffers = buffers,)) === scoped
        buffers[:policy_context][] = nothing
        @test PP.policy_context_hint((shared_buffers = buffers,)) === nothing
    end
end

@testset "Monte Carlo default follows the wider outer axis under V2" begin
    feat = _v2_feat()
    # (threads, workers) -> route. Every row is a measured point of the
    # 2026-09-02 B12/B13 grids; see _priority_outer_route_montecarlo.
    rows = [(12, 1, :threads), (6, 2, :threads), (4, 3, :threads),
            (3, 4, :process), (2, 6, :process), (1, 12, :process),
            (12, 12, :process), (8, 12, :process)]
    for (t, w, expect) in rows
        revised = PPr.OuterRouteTuning(mixed_dispatch = false, memory_aware = false, mc_route_by_core_budget = true,
                                       process_max_workers = w, outer_thread_budget = t)
        shipped = PPr.OuterRouteTuning(mixed_dispatch = false, memory_aware = false, mc_route_by_core_budget = false,
                                       process_max_workers = w, outer_thread_budget = t)
        for class in (:medium, :small)
            # The rule is the same on every machine class under V2: the class
            # thresholds were a proxy for the core comparison, not a separate
            # condition.
            @test PPr.default_outer_route(feat; tuning = revised, machine_class = class,
                                          threads_available = t > 1) === expect
        end
        @test PPr.default_outer_route(feat; tuning = shipped, machine_class = :medium,
                                      threads_available = t > 1) === (t > 1 ? :threads : :process)
    end
    wide = PPr.OuterRouteTuning(mixed_dispatch = false, memory_aware = false, mc_route_by_core_budget = true,
                                process_max_workers = 12, outer_thread_budget = 4)
    narrow = PPr.OuterRouteTuning(mixed_dispatch = false, memory_aware = false, mc_route_by_core_budget = false,
                                  process_max_workers = 12, outer_thread_budget = 4)
    # A small machine with a wide pool takes the process route under V2, and
    # the process arm is a candidate there; the shipped rule still never
    # affords it below :medium.
    @test PPr.default_outer_route(feat; tuning = wide, machine_class = :small,
                                  threads_available = true) === :process
    @test :process in PPr.outer_route_candidates(feat; tuning = wide, machine_class = :small,
                                                 threads_available = true)
    @test PPr.default_outer_route(feat; tuning = narrow, machine_class = :small,
                                  threads_available = true) === :threads
    @test !(:process in PPr.outer_route_candidates(feat; tuning = narrow, machine_class = :small,
                                                   threads_available = true))
    # Nor does a campaign below the size threshold.
    tiny = SCamp.campaign_route_features(samples = 8, n_sats = 1,
                                         density_family = "exponential", mission_time_s = 600.0)
    @test PPr.default_outer_route(tiny; tuning = wide, machine_class = :medium,
                                  threads_available = true) === :threads
end

@testset "Memory bounds the process route under V2" begin
    feat = _v2_feat()
    wide = PPr.OuterRouteTuning(mixed_dispatch = false, mc_route_by_core_budget = true, memory_aware = true,
                                process_max_workers = 12, outer_thread_budget = 4)
    shipped = PPr.OuterRouteTuning(mixed_dispatch = false, mc_route_by_core_budget = false, memory_aware = false,
                                   process_max_workers = 12, outer_thread_budget = 4)
    # Plenty of memory: the core comparison decides, as before.
    withenv("SPACEAGORA_MEMORY_BUDGET_GB" => "1024", "SPACEAGORA_PERF_WORKER_MEMORY_GB" => "0.001") do
        @test PPr.effective_process_workers(feat, wide) == 12
        @test PPr.default_outer_route(feat; tuning = wide, machine_class = :small,
                                      threads_available = true) === :process
    end
    # No memory for a second process: the process route is neither the
    # default nor a candidate, and with no worker threads the answer is serial.
    withenv("SPACEAGORA_MEMORY_BUDGET_GB" => "0.001") do
        @test PPr.effective_process_workers(feat, wide) == 0
        @test PPr.default_outer_route(feat; tuning = wide, machine_class = :large,
                                      threads_available = true) === :threads
        @test !(:process in PPr.outer_route_candidates(feat; tuning = wide, machine_class = :large,
                                                       threads_available = true))
        @test PPr.default_outer_route(feat; tuning = wide, machine_class = :large,
                                      threads_available = false) === :none
        # The shipped tuning is not memory-aware and keeps its answer.
        @test PPr.effective_process_workers(feat, shipped) == 12
        @test :process in PPr.outer_route_candidates(feat; tuning = shipped, machine_class = :large,
                                                     threads_available = true)
    end
end

@testset "The process worker cap honours SPACEAGORA_PERF_PROCS under V2" begin
    # Under V2 the default process cap is the usable core budget, cut first by
    # what memory can pay for (memory_worker_cap, floored at one worker) and
    # only then by SPACEAGORA_PERF_PROCS, which is an upper limit and never a
    # floor. Every input the cap reads is pinned here so the expectations do
    # not depend on the host: cores through SPACEAGORA_CORE_BUDGET, memory
    # through the same budget and per-worker knobs the testset above uses. A
    # 1 MB budget can never pay for this process's resident set, so memory
    # binds at zero workers; a 1 MB per-worker estimate against an unbounded
    # budget cannot bind on any host with a few megabytes free.
    try
        withenv("SPACEAGORA_CORE_BUDGET" => "3",
                "SPACEAGORA_MEMORY_BUDGET_GB" => "1048576",
                "SPACEAGORA_PERF_WORKER_MEMORY_GB" => "0.001") do
            PPr.refresh_machine_topology!()
            @test PPr.usable_core_budget() == 3
            @test PPr.memory_worker_cap() >= 3
            # The request binds when it is below the core budget.
            withenv_plan("SPACEAGORA_PERF_PROCS" => "2") do
                @test PPr.OuterRouteTuning().process_max_workers == 2
            end
            # Cores bind when the request exceeds them.
            withenv_plan("SPACEAGORA_PERF_PROCS" => "10") do
                @test PPr.OuterRouteTuning().process_max_workers == 3
            end
            # An unusable request leaves the other two bounds in charge.
            for raw in ("junk", "0", "-1")
                withenv_plan("SPACEAGORA_PERF_PROCS" => raw) do
                    @test PPr.OuterRouteTuning().process_max_workers == 3
                end
            end
            # Without V2 the cap is the core budget alone: neither memory nor
            # the request applies.
            withenv_plan("SPACEAGORA_PERF_PROCS" => "2"; adaptive = false) do
                @test PPr.OuterRouteTuning().process_max_workers == 3
            end
        end
        withenv("SPACEAGORA_CORE_BUDGET" => "3", "SPACEAGORA_MEMORY_BUDGET_GB" => "0.001") do
            PPr.refresh_machine_topology!()
            @test PPr.memory_worker_cap() == 0
            # Memory is applied before the request: a request of two cannot
            # raise a cap that memory has already cut to the one-worker floor.
            withenv_plan("SPACEAGORA_PERF_PROCS" => "2") do
                @test PPr.OuterRouteTuning().process_max_workers == 1
            end
            withenv_plan("SPACEAGORA_PERF_PROCS" => "junk") do
                @test PPr.OuterRouteTuning().process_max_workers == 1
            end
            # And without V2 memory is not consulted at all.
            withenv_plan("SPACEAGORA_PERF_PROCS" => "2"; adaptive = false) do
                @test PPr.OuterRouteTuning().process_max_workers == 3
            end
        end
    finally
        # Leave the process holding a snapshot of the real machine: later
        # tests in the same session read this cache.
        PPr.refresh_machine_topology!()
    end
end

@testset "The per-call width is the static one with or without V2" begin
    if Threads.nthreads() >= 4
        env_v2 = withenv_plan("SPACEAGORA_INNER_THREAD_BUDGET" => nothing) do
            PP.snapshot_policy_decision_env()
        end
        env_r5 = withenv_plan("SPACEAGORA_INNER_THREAD_BUDGET" => nothing; adaptive = false) do
            PP.snapshot_policy_decision_env()
        end
        PP.with_policy_context() do
            d = PP.thread_policy_decision(8; mode = :auto, threshold = 1,
                                          source = :v2_static_probe, env = env_v2)
            @test d.adaptive_enabled
            @test d.use_threads
            @test d.allotment == env_v2.inner_thread_budget
        end
        PP.with_policy_context() do
            d = PP.thread_policy_decision(8; mode = :auto, threshold = 1,
                                          source = :r5_probe, env = env_r5)
            @test !d.adaptive_enabled
            @test d.use_threads
            @test d.allotment == env_r5.inner_thread_budget
        end
    else
        @test_skip "needs >= 4 Julia threads"
    end
end

# Shared by the three cached-verdict testsets below: seed a signature with a
# heuristic verdict and a measured sweep cost.
function _v2_seed_heuristic!(SE, sig; sweep_ns)
    lock(SE._rhs_calib_lock) do
        delete!(SE._rhs_calib_cache, sig)
    end
    SE._rhs_calib_store_heuristic!(sig, 1.0e6; sweep_ns = sweep_ns)
    return nothing
end

_v2_entry(SE, sig, key) = lock(SE._rhs_calib_lock) do
    get(SE._rhs_calib_cache[sig], key, nothing)
end

_v2_charge!(SE, sig, ns) = lock(SE._rhs_calib_lock) do
    e = SE._rhs_calib_cache[sig]
    e["honoured_ns"] = Float64(get(e, "honoured_ns", 0.0)) + ns
end

@testset "A cached heuristic verdict is honored on a budget" begin
    SE = SpaceAGORA.SimulationEngine
    sig = "v6|machine=v2test|budget=8|sats=257p|effs=1|harm=1|eff=v2test|dens=NoAtmosphereModel|outer=0"
    withenv("SPACEAGORA_RHS_CALIBRATE" => "auto",
            "SPACEAGORA_RHS_CALIBRATION_PATH" => tempname() * ".toml") do
        # A verdict whose sweep cost was never measured is re-verified,
        # exactly as an equally unmeasured pinned plan is.
        SE._rhs_calib_store_heuristic!(sig, 1.0)
        @test SE._rhs_calib_cached_verdict(sig) === nothing
        # With the sweep's own cost on record the verdict is honored, and stays
        # honored as it reproduces.
        for _ in 1:3
            SE._rhs_calib_store_heuristic!(sig, 1.0; sweep_ns = 0.5e9)
            @test SE._rhs_calib_cached_verdict(sig) === :heuristic
        end
        # But only for a bounded number of calls: 0.5 s of sweep at a 5 % share
        # buys 10 s of honored solve time, which is two 5 s solves.
        @test _v2_entry(SE, sig, "honoured_ns") == 0.0
        honored_calls = 0
        while SE._rhs_calib_cached_verdict(sig) === :heuristic && honored_calls <= 10
            honored_calls += 1
            _v2_charge!(SE, sig, 5.0e9)
        end
        @test honored_calls == 2
        @test SE._rhs_calib_reverify_due(sig)
        # The honored clock persists through a save/load round trip, so the
        # budget is not refilled by restarting the process.
        SE._rhs_calib_save!()
        lock(SE._rhs_calib_lock) do
            empty!(SE._rhs_calib_cache)
            SE._rhs_calib_loaded[] = false
        end
        SE._rhs_calib_load!()
        @test _v2_entry(SE, sig, "honoured_ns") == 10.0e9
        @test SE._rhs_calib_cached_verdict(sig) === nothing
        # A pinned plan follows the same budget.
        SE._rhs_calib_store!(sig, SE._make_calib_satellite_batch_plan(), 1.0; sweep_ns = 0.5e9)
        @test SE._rhs_calib_cached_verdict(sig).mode === :satellite_batch
        _v2_charge!(SE, sig, 10.0e9)
        @test SE._rhs_calib_cached_verdict(sig) === nothing
        lock(SE._rhs_calib_lock) do
            delete!(SE._rhs_calib_cache, sig)
        end
    end
end

@testset "An exhausted heuristic verdict re-sweeps, and the sweep may replace it" begin
    SE = SpaceAGORA.SimulationEngine
    sig = "v6|machine=v2test|budget=8|sats=1025p|effs=2|harm=50|eff=v2retest|dens=NoAtmosphereModel|outer=0"
    withenv("SPACEAGORA_RHS_CALIBRATE" => "auto",
            "SPACEAGORA_RHS_CALIBRATION_PATH" => tempname() * ".toml") do
        _v2_seed_heuristic!(SE, sig; sweep_ns = 0.5e9)
        @test SE._rhs_calib_cached_verdict(sig) === :heuristic
        # Spend the budget: 10 s of honored solve time against a 0.5 s sweep.
        _v2_charge!(SE, sig, 10.0e9)
        @test SE._rhs_calib_cached_verdict(sig) === nothing
        # That miss is what makes _calibrate_rhs_plan_if_needed! sweep. This is
        # the sweep now preferring satellite_batch, written back the way the
        # sweep writes it back.
        SE._rhs_calib_store!(sig, SE._make_calib_satellite_batch_plan(), 1.0e6; sweep_ns = 0.5e9)
        @test _v2_entry(SE, sig, "mode") == "satellite_batch"
        @test _v2_entry(SE, sig, "honoured_ns") == 0.0
        # The new pin is honored at once: its own interval already bounds its error.
        v = SE._rhs_calib_cached_verdict(sig)
        @test v !== nothing && v !== :heuristic && v.mode === :satellite_batch
        lock(SE._rhs_calib_lock) do
            delete!(SE._rhs_calib_cache, sig)
        end
    end
end

@testset "A re-swept heuristic that is still best is re-confirmed, not thrown away" begin
    SE = SpaceAGORA.SimulationEngine
    sig = "v6|machine=v2test|budget=8|sats=1025p|effs=2|harm=50|eff=v2reconfirm|dens=NoAtmosphereModel|outer=0"
    withenv("SPACEAGORA_RHS_CALIBRATE" => "auto",
            "SPACEAGORA_RHS_CALIBRATION_PATH" => tempname() * ".toml") do
        _v2_seed_heuristic!(SE, sig; sweep_ns = 0.5e9)
        _v2_charge!(SE, sig, 10.0e9)
        @test SE._rhs_calib_cached_verdict(sig) === nothing
        # The re-sweep ends on the heuristic again: the clock restarts and the
        # next window is as long as the sweep just paid for, so the re-test
        # amortizes rather than being paid every campaign.
        SE._rhs_calib_store_heuristic!(sig, 1.0e6; sweep_ns = 0.6e9)
        @test _v2_entry(SE, sig, "honoured_ns") == 0.0
        @test _v2_entry(SE, sig, "sweep_ns") == 0.6e9
        @test SE._rhs_calib_cached_verdict(sig) === :heuristic
        # 0.6 s of sweep at a 5 % share buys 12 s of honored solve time.
        _v2_charge!(SE, sig, 11.0e9)
        @test !SE._rhs_calib_reverify_due(sig)
        @test SE._rhs_calib_cached_verdict(sig) === :heuristic
        _v2_charge!(SE, sig, 1.5e9)
        @test SE._rhs_calib_reverify_due(sig)
        @test SE._rhs_calib_cached_verdict(sig) === nothing
        lock(SE._rhs_calib_lock) do
            delete!(SE._rhs_calib_cache, sig)
        end
    end
end

@testset "A site that has not measured its work threads at any budget above one" begin
    # The fixed minimum budgets (4, and 16 for the GRAM density and thermal
    # callbacks) used to answer "no" here. Now the item threshold decides.
    if Base.Threads.nthreads() < 2
        @test_skip "needs julia --threads>=2"
    else
        PolicyEnv = SpaceAGORA.SimulationModel.PolicyDecisionEnvConfig
        for source in (:other, :density_callback, :thermal_callback, :dynamic_effectors)
            for budget in (2, 3)
                env = PolicyEnv(budget, false, true, true)
                d = PP.thread_policy_decision(8, env; mode = :auto, threshold = 4, source = source)
                @test !d.modeled
                @test d.use_threads
                @test d.allotment == budget
                # Below the item threshold the site still stays serial.
                below = PP.thread_policy_decision(3, env; mode = :auto, threshold = 4, source = source)
                @test !below.use_threads
            end
            # One thread of budget is never threaded.
            @test !PP.thread_policy_decision(
                8, PolicyEnv(1, false, true, true); mode = :auto, threshold = 4, source = source).use_threads
        end
    end
end
