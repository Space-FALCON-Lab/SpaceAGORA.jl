using Test
using SpaceAGORA

# SPACEAGORA_PARALLEL_POLICY_V2 / profile R6: the revised inner-policy and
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

@testset "R6 is R5 plus the V2 switch" begin
    @test PPr.parse_parallel_profile("R6") === PPr.R6
    @test PPr.parse_parallel_profile("policy_v2") === PPr.R6
    @test PPr.parallel_profile_name(PPr.R6) == "R6"
    r5 = PPr.profile_config(PPr.R5)
    r6 = PPr.profile_config(PPr.R6)
    @test r6.policy_v2 && !r5.policy_v2
    # Everything else identical, by construction.
    for name in fieldnames(PPr.ParallelProfileConfig)
        name in (:profile, :label, :policy_v2) && continue
        @test getfield(r5, name) == getfield(r6, name)
    end
    pairs5 = Dict(PPr.profile_env_pairs(PPr.R5; preserve_existing = false))
    pairs6 = Dict(PPr.profile_env_pairs(PPr.R6; preserve_existing = false))
    @test pairs5["SPACEAGORA_PARALLEL_POLICY_V2"] == "0"
    @test pairs6["SPACEAGORA_PARALLEL_POLICY_V2"] == "1"
    @test pairs6["SPACEAGORA_PARALLEL_PROFILE"] == "R6"
    # The switch is the only env-level difference.
    diffs = [k for k in keys(pairs6) if pairs5[k] != pairs6[k]]
    @test Set(diffs) == Set(["SPACEAGORA_PARALLEL_POLICY_V2", "SPACEAGORA_PARALLEL_PROFILE"])
end

@testset "R7 is R6 plus the predictive planner" begin
    @test PPr.parse_parallel_profile("R7") === PPr.R7
    @test PPr.parse_parallel_profile("r7_predictive") === PPr.R7
    @test PPr.parse_parallel_profile("predictive") === PPr.R7
    @test PPr.parallel_profile_name(PPr.R7) == "R7"
    r6 = PPr.profile_config(PPr.R6)
    r7 = PPr.profile_config(PPr.R7)
    @test r7.label == "r7_predictive"
    # R7 keeps the V2 switch: it is R6 plus a planner, not an alternative to it.
    @test r7.policy_v2
    # Everything else identical, by construction.
    for name in fieldnames(PPr.ParallelProfileConfig)
        name in (:profile, :label) && continue
        @test getfield(r6, name) == getfield(r7, name)
    end
    pairs6 = Dict(PPr.profile_env_pairs(PPr.R6; preserve_existing = false))
    pairs7 = Dict(PPr.profile_env_pairs(PPr.R7; preserve_existing = false))
    @test pairs7["SPACEAGORA_PARALLEL_POLICY_V2"] == "1"
    @test pairs7["SPACEAGORA_PARALLEL_PROFILE"] == "R7"
    # The profile name is the only env-level difference from R6.
    diffs = [k for k in keys(pairs7) if pairs6[k] != pairs7[k]]
    @test Set(diffs) == Set(["SPACEAGORA_PARALLEL_PROFILE"])
end

@testset "The switch is snapshotted, default off" begin
    withenv("SPACEAGORA_PARALLEL_POLICY_V2" => nothing) do
        @test !PP.policy_v2_enabled()
        @test !PP.snapshot_policy_decision_env().policy_v2
        @test !PPr.OuterRouteTuning().mc_route_by_core_budget
    end
    withenv("SPACEAGORA_PARALLEL_POLICY_V2" => "1") do
        @test PP.policy_v2_enabled()
        @test PP.snapshot_policy_decision_env().policy_v2
        @test PPr.OuterRouteTuning().mc_route_by_core_budget
    end
end

@testset "Hint confidence width scales with the arm's spread under V2" begin
    # Four samples: 0.8, 1.2, 0.8, 1.2 ms. Mean 1.0 ms, std 0.2 ms.
    spread = PP.AdaptiveChoiceStats(
        samples = 4, successes = 4, failures = 0,
        elapsed_sum_ns = 4.0e6, elapsed_sq_sum_ns = 2 * 0.64e12 + 2 * 1.44e12,
    )
    flat = PP.AdaptiveChoiceStats(
        samples = 4, successes = 4, failures = 0,
        elapsed_sum_ns = 4.0e6, elapsed_sq_sum_ns = 4 * 1.0e12,
    )
    total = Int64(8)
    mean0, w0 = PP._hint_mean_and_width(spread, total, 1.5)
    mean1, w1 = PP._hint_mean_and_width(spread, total, 1.5; scaled = true)
    @test mean0 ≈ 1.0e6 && mean1 ≈ 1.0e6
    # Shipped: a few nanoseconds against a millisecond mean -- the bound is the
    # mean, so the chooser was greedy.
    @test w0 < 10.0
    @test w1 ≈ w0 * 2.0e5
    _, wflat = PP._hint_mean_and_width(flat, total, 1.5; scaled = true)
    @test wflat == 0.0
    # The chooser threads the flag through; both must still return a candidate.
    sig = "profile=test|machine=test|src=v2_probe|items=5_8|thr=1|budget=5_8|outer=0|heavy_only=0|heavy=1"
    cands = PP._hint_candidate_allotments(8, 8)
    a = PP._hint_choose_allotment(sig, cands)
    b = PP._hint_choose_allotment(sig, cands; scaled_width = true)
    @test a.allotment in cands && b.allotment in cands
end

@testset "Hint gate fails closed on an unmeasured source under V2" begin
    env_off = withenv("SPACEAGORA_PARALLEL_POLICY_V2" => nothing) do
        PP.snapshot_policy_decision_env()
    end
    env_on = withenv("SPACEAGORA_PARALLEL_POLICY_V2" => "1") do
        PP.snapshot_policy_decision_env()
    end
    @test env_off.hint_work_ratio > 0.0
    PP.with_policy_context() do
        # No observation yet for this source in this context.
        @test PP._hint_layer_pays(:v2_gate_probe, env_off)
        @test !PP._hint_layer_pays(:v2_gate_probe, env_on)
        # One large observation opens the gate either way.
        PP.record_policy_observation!(
            :v2_gate_probe; mode = :auto, num_items = 8, use_threads = false,
            elapsed_ns = 10^9, env = env_on)
        @test PP._hint_layer_pays(:v2_gate_probe, env_on)
        @test PP._hint_layer_pays(:v2_gate_probe, env_off)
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
        @test haskey(scoped.adaptive_state, :v2_ctx_explicit)
        @test scoped.adaptive_state[:v2_ctx_explicit].elapsed_ema_ns ≈ 5_000.0

        fetch(Threads.@spawn PP.record_policy_observation!(
            :v2_ctx_implicit; mode = :auto, num_items = 4, use_threads = false,
            elapsed_ns = 5_000, env = env))
        @test !haskey(scoped.adaptive_state, :v2_ctx_implicit)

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
        revised = PPr.OuterRouteTuning(mc_route_by_core_budget = true,
                                       process_max_workers = w, outer_thread_budget = t)
        shipped = PPr.OuterRouteTuning(mc_route_by_core_budget = false,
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
    wide = PPr.OuterRouteTuning(mc_route_by_core_budget = true,
                                process_max_workers = 12, outer_thread_budget = 4)
    narrow = PPr.OuterRouteTuning(mc_route_by_core_budget = false,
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
    wide = PPr.OuterRouteTuning(mc_route_by_core_budget = true, memory_aware = true,
                                process_max_workers = 12, outer_thread_budget = 4)
    shipped = PPr.OuterRouteTuning(mc_route_by_core_budget = false, memory_aware = false,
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
            withenv("SPACEAGORA_PARALLEL_POLICY_V2" => "1", "SPACEAGORA_PERF_PROCS" => "2") do
                @test PPr.OuterRouteTuning().process_max_workers == 2
            end
            # Cores bind when the request exceeds them.
            withenv("SPACEAGORA_PARALLEL_POLICY_V2" => "1", "SPACEAGORA_PERF_PROCS" => "10") do
                @test PPr.OuterRouteTuning().process_max_workers == 3
            end
            # An unusable request leaves the other two bounds in charge.
            for raw in ("junk", "0", "-1")
                withenv("SPACEAGORA_PARALLEL_POLICY_V2" => "1", "SPACEAGORA_PERF_PROCS" => raw) do
                    @test PPr.OuterRouteTuning().process_max_workers == 3
                end
            end
            # Without V2 the cap is the core budget alone: neither memory nor
            # the request applies.
            withenv("SPACEAGORA_PARALLEL_POLICY_V2" => nothing, "SPACEAGORA_PERF_PROCS" => "2") do
                @test PPr.OuterRouteTuning().process_max_workers == 3
            end
        end
        withenv("SPACEAGORA_CORE_BUDGET" => "3", "SPACEAGORA_MEMORY_BUDGET_GB" => "0.001") do
            PPr.refresh_machine_topology!()
            @test PPr.memory_worker_cap() == 0
            # Memory is applied before the request: a request of two cannot
            # raise a cap that memory has already cut to the one-worker floor.
            withenv("SPACEAGORA_PARALLEL_POLICY_V2" => "1", "SPACEAGORA_PERF_PROCS" => "2") do
                @test PPr.OuterRouteTuning().process_max_workers == 1
            end
            withenv("SPACEAGORA_PARALLEL_POLICY_V2" => "1", "SPACEAGORA_PERF_PROCS" => "junk") do
                @test PPr.OuterRouteTuning().process_max_workers == 1
            end
            # And without V2 memory is not consulted at all.
            withenv("SPACEAGORA_PARALLEL_POLICY_V2" => nothing, "SPACEAGORA_PERF_PROCS" => "2") do
                @test PPr.OuterRouteTuning().process_max_workers == 3
            end
        end
    finally
        # Leave the process holding a snapshot of the real machine: later
        # tests in the same session read this cache.
        PPr.refresh_machine_topology!()
    end
end

@testset "V2 takes the static width on the per-call path" begin
    if Threads.nthreads() >= 4
        env_v2 = withenv("SPACEAGORA_PARALLEL_POLICY_V2" => "1",
                         "SPACEAGORA_PARALLEL_POLICY_ADAPTIVE" => "1",
                         "SPACEAGORA_INNER_THREAD_BUDGET" => nothing) do
            PP.snapshot_policy_decision_env()
        end
        env_r5 = withenv("SPACEAGORA_PARALLEL_POLICY_V2" => nothing,
                         "SPACEAGORA_PARALLEL_POLICY_ADAPTIVE" => "1",
                         "SPACEAGORA_INNER_THREAD_BUDGET" => nothing) do
            PP.snapshot_policy_decision_env()
        end
        PP.with_policy_context() do
            d = PP.thread_policy_decision(8; mode = :auto, threshold = 1,
                                          source = :v2_static_probe, env = env_v2)
            @test d.adaptive_enabled
            @test d.use_threads
            @test d.allotment == env_v2.inner_thread_budget
            # The hint path was not entered: no signature was built.
            @test PP.policy_telemetry_snapshot().last_signature == ""
        end
        PP.with_policy_context() do
            PP.thread_policy_decision(8; mode = :auto, threshold = 1,
                                      source = :r5_probe, env = env_r5)
            @test !isempty(PP.policy_telemetry_snapshot().last_signature)
        end
    else
        @test_skip "needs >= 4 Julia threads"
    end
end

# Shared by the three cached-verdict testsets below: seed a signature with a
# heuristic verdict that has reproduced `votes` times and a measured sweep
# cost, and present it as a long solve.
function _v2_seed_heuristic!(SE, sig; votes, sweep_ns, solve_ns = 5.0e9)
    lock(SE._rhs_calib_lock) do
        delete!(SE._rhs_calib_cache, sig)
    end
    for _ in 1:votes
        SE._rhs_calib_store_heuristic!(sig, 1.0e6; sweep_ns = sweep_ns)
    end
    lock(SE._rhs_calib_lock) do
        SE._rhs_calib_cache[sig]["solve_ns"] = solve_ns
    end
    return nothing
end

_v2_entry(SE, sig, key) = lock(SE._rhs_calib_lock) do
    get(SE._rhs_calib_cache[sig], key, nothing)
end

_v2_charge!(SE, sig, ns) = lock(SE._rhs_calib_lock) do
    e = SE._rhs_calib_cache[sig]
    e["honoured_ns"] = Float64(get(e, "honoured_ns", 0.0)) + ns
end

@testset "V2 honors a cached heuristic verdict on a long solve, on a budget" begin
    SE = SpaceAGORA.SimulationEngine
    sig = "v6|machine=v2test|budget=8|sats=257p|effs=1|harm=1|eff=v2test|dens=NoAtmosphereModel|outer=0"
    withenv("SPACEAGORA_RHS_CALIBRATE" => "auto",
            "SPACEAGORA_RHS_CALIBRATE_REVERIFY_SHARE" => "0.05",
            "SPACEAGORA_RHS_CALIBRATION_PATH" => tempname() * ".toml") do
        setsolve = ns -> lock(SE._rhs_calib_lock) do
            SE._rhs_calib_cache[sig]["solve_ns"] = ns
        end
        # A verdict whose sweep cost was never measured is re-verified on a long
        # solve, exactly as an equally unmeasured pinned plan is.
        SE._rhs_calib_store_heuristic!(sig, 1.0)
        setsolve(5.0e9)
        @test SE._rhs_calib_solve_exceeds_threshold(sig)
        @test SE._rhs_calib_cached_verdict(sig, false) === nothing
        @test SE._rhs_calib_cached_verdict(sig, true) === nothing
        # With the sweep's own cost on record the verdict is honored, and stays
        # honored as it reproduces.
        for _ in 1:3
            SE._rhs_calib_store_heuristic!(sig, 1.0; sweep_ns = 0.5e9)
            setsolve(5.0e9)
            @test SE._rhs_calib_cached_verdict(sig, true) === :heuristic
        end
        @test SE._rhs_calib_heuristic_votes(sig) == 4
        @test SE._rhs_calib_heuristic_votes(sig) >= SE._rhs_calibrate_heuristic_votes_needed()
        # But only for a bounded number of calls: reproduction is a record of
        # what the sweep has said, not an exemption from ever asking again.
        # 0.5 s of sweep at a 5 % share buys 10 s of honored solve time, which
        # is two of these 5 s solves.
        @test _v2_entry(SE, sig, "honoured_ns") == 0.0
        honored_calls = 0
        while SE._rhs_calib_cached_verdict(sig, true) === :heuristic && honored_calls <= 10
            honored_calls += 1
            _v2_charge!(SE, sig, 5.0e9)
        end
        @test honored_calls == 2
        @test SE._rhs_calib_reverify_due(sig)
        @test SE._rhs_calib_cached_verdict(sig, true) === nothing
        # The vote count and the honored clock both persist through a save/load
        # round trip, so the budget is not refilled by restarting the process.
        SE._rhs_calib_save!()
        lock(SE._rhs_calib_lock) do
            empty!(SE._rhs_calib_cache)
            SE._rhs_calib_loaded[] = false
        end
        @test SE._rhs_calib_heuristic_votes(sig) == 4
        @test _v2_entry(SE, sig, "honoured_ns") == 10.0e9
        @test SE._rhs_calib_cached_verdict(sig, true) === nothing
        # A short solve honors any cached verdict, as shipped: the budget is a
        # long-solve rule, and the exhausted clock does not change that.
        setsolve(0.5e9)
        @test SE._rhs_calib_cached_verdict(sig, false) === :heuristic
        @test SE._rhs_calib_cached_verdict(sig, true) === :heuristic
        # A cached PLAN is still re-swept on a long solve, switch or not, and a
        # pinned plan reports no heuristic votes.
        SE._rhs_calib_store!(sig, SE._make_calib_satellite_batch_plan(), 1.0)
        @test SE._rhs_calib_heuristic_votes(sig) == 0
        setsolve(5.0e9)
        @test SE._rhs_calib_cached_verdict(sig, true) === nothing
        @test SE._rhs_calib_cached_verdict(sig, false) === nothing
        setsolve(0.5e9)
        @test SE._rhs_calib_cached_verdict(sig, true) !== nothing
        lock(SE._rhs_calib_lock) do
            delete!(SE._rhs_calib_cache, sig)
        end
    end
end

@testset "An exhausted heuristic verdict re-sweeps, and the sweep may replace it" begin
    SE = SpaceAGORA.SimulationEngine
    sig = "v6|machine=v2test|budget=8|sats=1025p|effs=2|harm=50|eff=v2retest|dens=NoAtmosphereModel|outer=0"
    withenv("SPACEAGORA_RHS_CALIBRATE" => "auto",
            "SPACEAGORA_RHS_CALIBRATE_REVERIFY_SHARE" => "0.05",
            "SPACEAGORA_RHS_CALIBRATION_PATH" => tempname() * ".toml") do
        _v2_seed_heuristic!(SE, sig; votes = 3, sweep_ns = 0.5e9)
        @test SE._rhs_calib_cached_verdict(sig, true) === :heuristic
        # Spend the budget: 10 s of honored solve time against a 0.5 s sweep.
        _v2_charge!(SE, sig, 10.0e9)
        @test SE._rhs_calib_cached_verdict(sig, true) === nothing
        # That miss is what makes _calibrate_rhs_plan_if_needed! sweep. This is
        # the sweep now preferring satellite_batch, written back the way the
        # sweep writes it back.
        SE._rhs_calib_store!(sig, SE._make_calib_satellite_batch_plan(), 1.0e6; sweep_ns = 0.5e9)
        @test _v2_entry(SE, sig, "mode") == "satellite_batch"
        @test _v2_entry(SE, sig, "honoured_ns") == 0.0
        @test _v2_entry(SE, sig, "plan_votes") == 1
        # The solve length survives the switch, so the shape is still long.
        @test _v2_entry(SE, sig, "solve_ns") == 5.0e9
        # A plan pinned by one sweep re-verifies on the next long solve; a
        # second agreeing sweep confirms it and the verdict has changed.
        @test SE._rhs_calib_cached_verdict(sig, true) === nothing
        SE._rhs_calib_store!(sig, SE._make_calib_satellite_batch_plan(), 1.0e6; sweep_ns = 0.5e9)
        @test _v2_entry(SE, sig, "plan_votes") == 2
        v = SE._rhs_calib_cached_verdict(sig, true)
        @test v !== nothing && v !== :heuristic
        @test v.mode === :satellite_batch
        lock(SE._rhs_calib_lock) do
            delete!(SE._rhs_calib_cache, sig)
        end
    end
end

@testset "A re-swept heuristic that is still best is re-confirmed, not thrown away" begin
    SE = SpaceAGORA.SimulationEngine
    sig = "v6|machine=v2test|budget=8|sats=1025p|effs=2|harm=50|eff=v2reconfirm|dens=NoAtmosphereModel|outer=0"
    withenv("SPACEAGORA_RHS_CALIBRATE" => "auto",
            "SPACEAGORA_RHS_CALIBRATE_REVERIFY_SHARE" => "0.05",
            "SPACEAGORA_RHS_CALIBRATION_PATH" => tempname() * ".toml") do
        _v2_seed_heuristic!(SE, sig; votes = 3, sweep_ns = 0.5e9)
        _v2_charge!(SE, sig, 10.0e9)
        @test SE._rhs_calib_cached_verdict(sig, true) === nothing
        # The re-sweep ends on the heuristic again. It is one more vote, not a
        # fresh start: the clock restarts and the next window is as long as the
        # one just spent, so the re-test amortizes rather than being paid every
        # campaign.
        SE._rhs_calib_store_heuristic!(sig, 1.0e6; sweep_ns = 0.6e9)
        @test SE._rhs_calib_heuristic_votes(sig) == 4
        @test _v2_entry(SE, sig, "honoured_ns") == 0.0
        @test _v2_entry(SE, sig, "sweep_ns") == 0.6e9
        @test _v2_entry(SE, sig, "solve_ns") == 5.0e9
        @test SE._rhs_calib_cached_verdict(sig, true) === :heuristic
        # 0.6 s of sweep at a 5 % share buys 12 s of honored solve time.
        _v2_charge!(SE, sig, 11.0e9)
        @test !SE._rhs_calib_reverify_due(sig)
        @test SE._rhs_calib_cached_verdict(sig, true) === :heuristic
        _v2_charge!(SE, sig, 1.5e9)
        @test SE._rhs_calib_reverify_due(sig)
        @test SE._rhs_calib_cached_verdict(sig, true) === nothing
        lock(SE._rhs_calib_lock) do
            delete!(SE._rhs_calib_cache, sig)
        end
    end
end

@testset "Density callback width ladder and no-regret chooser" begin
    SE = SpaceAGORA.SimulationEngine
    @test SE._callback_width_candidates(12) == [1, 2, 4, 8, 12]
    @test SE._callback_width_candidates(8) == [1, 2, 4, 8]
    @test SE._callback_width_candidates(1) == [1]
    @test SE._callback_width_candidates(3) == [1, 2, 3]
    # Static width 8 measured at 50; width 4 at 40 clears a 10% margin.
    @test SE._choose_callback_width(Dict(1 => 100.0, 2 => 60.0, 4 => 40.0, 8 => 50.0), 8, 0.10) == 4
    # Inside the margin: static retained (0 = no override).
    @test SE._choose_callback_width(Dict(1 => 100.0, 2 => 60.0, 4 => 46.0, 8 => 50.0), 8, 0.10) == 0
    # Static fastest: retained.
    @test SE._choose_callback_width(Dict(1 => 100.0, 4 => 60.0, 8 => 50.0), 8, 0.10) == 0
    # Static unmeasurable: the best measured candidate is taken.
    @test SE._choose_callback_width(Dict(1 => 100.0, 4 => 60.0, 8 => Inf), 8, 0.10) == 4
    # Ties resolve to the narrower width.
    @test SE._choose_callback_width(Dict(2 => 40.0, 4 => 40.0, 8 => 50.0), 8, 0.10) == 2
end
