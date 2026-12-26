module GramProcessEarnedStartTests

# The GRAM process service under `auto` starts only when the run's projected
# remaining GRAM time repays its startup. No test here starts a worker: the
# start itself is a stub, and the callback's decision is driven with injected
# timings.

using Test
using SpaceAGORA

include(joinpath(@__DIR__, "..", "..", "helpers", "withenv_plan.jl"))
const SM = SpaceAGORA.SimulationModel
const EM = SM.EnvironmentModels
const CB = SM.SimulationCallbacks
const PPol = CB.ParallelPolicy
const PP = SpaceAGORA.ParallelProcess

# A raw core with no native GRAM: enough for the callback's eligibility checks.
struct EarnedCore end
EM._gram_core_wind_is_history_dependent(::EarnedCore) = false

recipe() = Dict{Symbol, Any}(:planet_name => "earth", :earned_start_test => true)
model() = EM.GRAMAtmosphereModel(EarnedCore(), ReentrantLock(), recipe())
# What the callback keys on: the model's recipe plus the coordinator's kernels.
full_recipe() = CB._gram_process_recipe(model())

# A trial that has decided on `:serial` at `serial_s` seconds per batch.
function decided_trial(serial_s)
    tc = PPol.TimedChoice([:serial, :pool])
    for _ in 1:PPol.TRIAL_SAMPLES
        PPol.record!(tc, :serial, serial_s)
        PPol.record!(tc, :pool, 2 * serial_s)
    end
    PPol.next_option(tc)
    return tc
end

stub_p(batches; serial_batch=Inf) = (shared_buffers=(gram_batches_seen=Ref(batches), gram_process_ask_at=Ref(0),
    gram_serial_batch_s=Ref(serial_batch)),)

function clean!()
    lock(CB._GRAM_PROCESS_LOCK) do
        empty!(CB._GRAM_PROCESS_STARTS)
        empty!(CB._GRAM_PROCESS_MEASURED_S)
    end
    PP.clear_density_service_failures!()
    lock(() -> (PP._DENSITY_READY[] = nothing), PP._DENSITY_READY_LOCK)
end

# The pool's own record that `width` workers hold `recipe`'s model.
function mark_pool_up!(r, width)
    lock(PP._DENSITY_READY_LOCK) do
        PP._DENSITY_READY[] = (; recipe=r, workers_all=collect(1:width), ready=collect(1:width))
    end
end

@testset "the earn rule needs three times the startup" begin
    @test CB._gram_process_earns(30.0, 10.0)
    @test !CB._gram_process_earns(29.9, 10.0)
    @test CB._gram_process_earns(0.0, 0.0)
end

@testset "remaining batches extrapolate the batch rate in mission time" begin
    @test CB._gram_remaining_batches(100.0, 0.0, 1100.0, 50) == 500.0
    @test CB._gram_remaining_batches(0.0, 0.0, 100.0, 0) == 0.0    # nothing seen yet
    @test CB._gram_remaining_batches(200.0, 0.0, 100.0, 10) == 0.0 # past the end
end

@testset "startup estimate: warm, measured, then the trx50 default" begin
    clean!()
    try
        @test CB._gram_process_startup_estimate(8, true) == 0.0
        @test CB._gram_process_startup_estimate(8, false) == 9.0 + 1.15 * 8
        CB._GRAM_PROCESS_MEASURED_S[8] = 21.5
        @test CB._gram_process_startup_estimate(8, false) == 21.5
        @test CB._gram_process_startup_estimate(8, true) == 0.0
        @test CB._gram_process_startup_estimate(4, false) == 9.0 + 1.15 * 4  # other width
    finally
        clean!()
    end
end

@testset "concurrent callers start the service once" begin
    clean!()
    calls = Threads.Atomic{Int}(0)
    function ensure(width; constructor_kwargs)
        Threads.atomic_add!(calls, 1)
        sleep(0.2)
        mark_pool_up!(constructor_kwargs, width)
        return [1]
    end
    try
        tasks = fetch.([Threads.@spawn CB._gram_process_start!(recipe(), 3; ensure) for _ in 1:16])
        started = filter(!isnothing, tasks)
        @test length(started) == 1
        wait(only(started))
        @test calls[] == 1
        @test CB._gram_process_ready(recipe())
        @test haskey(CB._GRAM_PROCESS_MEASURED_S, 3)
        @test CB._gram_process_started_width(recipe()) == 3
        @test CB._gram_process_start!(recipe(), 3; ensure) === nothing   # ready is not restarted
    finally
        clean!()
    end
end

@testset "the width is decided once per recipe" begin
    clean!()
    widths = Int[]
    ensure(width; constructor_kwargs) = (push!(widths, width); mark_pool_up!(constructor_kwargs, width); [1])
    try
        wait(CB._gram_process_start!(recipe(), 6; ensure))
        # A later batch computes another width (the memory cap moved): no new start.
        @test CB._gram_process_start!(recipe(), 4; ensure) === nothing
        @test CB._gram_process_start!(recipe(), 8; ensure) === nothing
        @test widths == [6]
        @test CB._gram_process_started_width(recipe()) == 6
    finally
        clean!()
    end
end

@testset "a shut-down pool is not ready and restarts at its first width" begin
    clean!()
    widths = Int[]
    ensure(width; constructor_kwargs) = (push!(widths, width); mark_pool_up!(constructor_kwargs, width); [1])
    try
        wait(CB._gram_process_start!(recipe(), 3; ensure))
        @test CB._gram_process_ready(recipe())
        PP.shutdown_density_workers!()
        @test !CB._gram_process_ready(recipe())          # the starts table still holds the record
        wait(CB._gram_process_start!(recipe(), 5; ensure))
        @test widths == [3, 3]
        @test CB._gram_process_ready(recipe())
    finally
        clean!()
    end
end

@testset "under auto the batch path declines a pool that is not ready" begin
    withenv("SPACEAGORA_GRAM_PROCESS_POOL" => "auto", "SPACEAGORA_GRAM_PROCESS_POOL_WORKERS" => "2") do
        clean!()
        try
            lock(() -> (CB._GRAM_PROCESS_STARTS[full_recipe()] = (width=2, starting=false)), CB._GRAM_PROCESS_LOCK)
            n = 2
            p = (args=(environment_model=(planet=(T_ref=300.0,),),),)
            serve() = CB._gram_process_pool_batch_eval!(
                zeros(n), zeros(n), fill(CB.SVector{3, Float64}(0.0, 0.0, 0.0), n), model(),
                fill(400e3, n), zeros(n), zeros(n), 0.0, false, p; auto_process=true)
            @test !serve()   # recorded as started, but the pool is down: no synchronous start
            @test isempty(PP.density_process_pool().workers)
        finally
            clean!()
        end
    end
end

@testset "a failed start is remembered against the recipe" begin
    clean!()
    try
        t = CB._gram_process_start!(recipe(), 2; ensure=(w; constructor_kwargs) -> error("no workers"))
        wait(t)
        @test !CB._gram_process_ready(recipe())
        @test PP.density_service_failed(recipe())
    finally
        clean!()
    end
end

@testset "the callback starts the service only for a run that repays it" begin
    withenv_plan("SPACEAGORA_GRAM_PROCESS_POOL" => "auto", "SPACEAGORA_GRAM_PROCESS_POOL_WORKERS" => "2") do
        clean!()
        # The default startup depends on the width, which depends on free memory,
        # and the boundary check needs an exact startup.
        lock(CB._GRAM_PROCESS_LOCK) do
            for w in 1:64
                CB._GRAM_PROCESS_MEASURED_S[w] = 10.0
            end
        end
        width = CB._gram_process_width()
        startup = 10.0
        started = Any[]
        start(r, w) = (push!(started, (r, w)); nothing)
        consider(trial, batches, t, t_end) = CB._gram_process_consider!(
            stub_p(batches), trial, model(), false, t, (0.0, t_end); start)
        try
            # 1 s batches, 128 done at t = 128: the remaining batches equal the
            # remaining mission seconds, and the arithmetic is exact.
            consider(decided_trial(1.0), 128, 128.0, 128.0 + 3 * startup - 1)
            @test isempty(started)                                    # short run: no start
            consider(decided_trial(1.0), 128, 128.0, 128.0 + 3 * startup)
            @test length(started) == 1                                # exactly at the factor
            @test started[1] == (full_recipe(), width)

            empty!(started)
            # Early steps are short: 5 batches by t = 0.5 project 1.2e4 more.
            consider(decided_trial(1.0), 5, 0.5, 1200.0)
            @test isempty(started)                                    # before 5% of the span
            # Past the span gate (t = 1e5 of 1e6), 100 batches at 1 s project 900 s
            # against 30 s, so each refusal below is the rule named in its comment.
            consider(decided_trial(1.0), 100, 1.0e5, 1.0e6)
            @test length(started) == 1                                # control: would start
            empty!(started)
            clean!()
            lock(CB._GRAM_PROCESS_LOCK) do
                for w in 1:64
                    CB._GRAM_PROCESS_MEASURED_S[w] = 10.0
                end
            end
            consider(PPol.TimedChoice([:serial, :pool]), 100, 1.0e5, 1.0e6)
            @test isempty(started)                                    # trial undecided
            withenv("SPACEAGORA_GRAM_PROCESS_POOL" => "off") do
                consider(decided_trial(1.0), 100, 1.0e5, 1.0e6)
            end
            @test isempty(started)                                    # pool off
            PP.record_density_service_failure!(full_recipe(), "test")
            consider(decided_trial(1.0), 100, 1.0e5, 1.0e6)
            @test isempty(started)                                    # service failed earlier
        finally
            clean!()
        end
    end
end

@testset "a ready service joins the trial against the decided route" begin
    withenv_plan("SPACEAGORA_GRAM_PROCESS_POOL" => "auto", "SPACEAGORA_GRAM_PROCESS_POOL_WORKERS" => "2") do
        clean!()
        try
            lock(CB._GRAM_PROCESS_LOCK) do
                CB._GRAM_PROCESS_STARTS[full_recipe()] = (width=2, starting=false)
            end
            mark_pool_up!(full_recipe(), 2)
            trial = decided_trial(1.0)
            CB._gram_process_consider!(stub_p(1), trial, model(), false, 1.0, (0.0, 2.0);
                                       start=(r, w) -> error("must not start"))
            @test trial.options == [:serial, :process]
            @test trial.decision === nothing
            @test all(isempty, trial.samples)
            # Process wins only by the usual margin.
            for _ in 1:PPol.TRIAL_SAMPLES
                PPol.record!(trial, :serial, 1.0)
                PPol.record!(trial, :process, 0.8)
            end
            @test PPol.next_option(trial) === :process
        finally
            clean!()
        end
    end
end

@testset "the earned start projects the GRAM batch, not the whole step" begin
    withenv_plan("SPACEAGORA_GRAM_PROCESS_POOL" => "auto", "SPACEAGORA_GRAM_PROCESS_POOL_WORKERS" => "2") do
        clean!()
        startup = CB._gram_process_startup_estimate(CB._gram_process_width(), false)
        started = Any[]
        start(r, w) = (push!(started, (r, w)); nothing)
        # A 4 s decided step median holding a 1 s GRAM batch: the 3 x startup test
        # is passed at 100 remaining steps only by the step time.
        t_end = 100.0 + (3 * startup) / 4 + 1
        try
            CB._gram_process_consider!(stub_p(100), decided_trial(4.0), model(), false, 100.0,
                                       (0.0, t_end); start)
            @test length(started) == 1
            empty!(started)
            CB._gram_process_consider!(stub_p(100; serial_batch=1.0), decided_trial(4.0), model(), false,
                                       100.0, (0.0, t_end); start)
            @test isempty(started)
            empty!(started)
            # After a refusal the question waits until the batches have doubled.
            p = stub_p(100; serial_batch=1.0)
            ask() = CB._gram_process_consider!(p, decided_trial(4.0), model(), false, 100.0, (0.0, t_end); start)
            ask()
            p.shared_buffers.gram_serial_batch_s[] = Inf    # from here on the run would earn it
            p.shared_buffers.gram_batches_seen[] = 199
            ask()
            @test isempty(started)
            p.shared_buffers.gram_batches_seen[] = 200
            ask()
            @test length(started) == 1
        finally
            clean!()
        end
    end
end

# ---- the in-process trial: whole-step samples, warm-up, build charge ----

stub_pending_p(batches; build=NaN, serial_batch=Inf) = (shared_buffers=(gram_batches_seen=Ref(batches),
    gram_pool_build_s=Ref(build), gram_serial_batch_s=Ref(serial_batch),
    gram_step_pending=Ref{Any}(nothing)),)

@testset "a step's sample is the time from its entry to the next entry" begin
    p = stub_pending_p(0)
    tc = PPol.TimedChoice([:serial, :pool])
    p.shared_buffers.gram_step_pending[] = (tc, :pool, UInt64(1_000_000_000))
    CB._gram_close_step!(p, UInt64(1_250_000_000))
    @test tc.samples[2] == [0.25]
    @test p.shared_buffers.gram_step_pending[] === nothing
    CB._gram_close_step!(p, UInt64(2_000_000_000))   # nothing pending: no sample
    @test tc.samples[2] == [0.25]
end

@testset "a stand-in integrator runs serial and leaves the run's trial alone" begin
    tc = PPol.TimedChoice([:serial, :pool]; samples=5, warmup=2)
    p = stub_pending_p(0)
    @test CB._gram_batch_route(p, tc, 8, 0.0, nothing) === :serial
    @test tc.decision === nothing
    @test p.shared_buffers.gram_batches_seen[] == 0
    @test CB._gram_batch_route(p, nothing, 8, 0.0, nothing) === :pool   # explicit on
    @test CB._gram_batch_route(p, tc, 8, 10.0, (0.0, 1000.0)) === :serial
    @test p.shared_buffers.gram_batches_seen[] == 1
end

@testset "a short run declines the pool before it is built" begin
    # 0.01 s per serial GRAM batch; the default build for 8 clones is 0.4 s, so
    # the pool is tried only if more than 3 x 0.4 / 0.01 = 120 steps remain.
    function trial_after_serial(t_end; step=0.01, batch=0.01)
        tc = PPol.TimedChoice([:serial, :pool]; samples=5, warmup=0)
        for _ in 1:5
            PPol.record!(tc, :serial, step)
        end
        CB._gram_trial_prepare!(stub_pending_p(99; serial_batch=batch), tc, 8, 100.0, (0.0, t_end))
        return tc
    end
    # The bound is the GRAM batch, not the step: a slow step with a cheap batch
    # leaves the pool too little to save (trx50 Earth 256, 2026-12-12).
    @test trial_after_serial(100.0 + 121.0; step=0.05, batch=0.002).decision === :serial
    short = trial_after_serial(100.0 + 119.0)
    @test short.decision === :serial
    @test PPol.next_option(short) === :serial
    long = trial_after_serial(100.0 + 121.0)
    @test long.decision === nothing
    @test PPol.next_option(long) === :pool
    @test long.hurdle[2] ≈ 3 * 0.05 * 8
end

@testset "a built pool is charged no hurdle: its build is already paid" begin
    # Built in 2 s. A 50% win per step cannot repay a 6 s charge over about 1
    # remaining step, but the build is sunk, so the pool keeps it.
    function verdict(t)
        tc = PPol.TimedChoice([:serial, :pool]; samples=5, warmup=0)
        p = stub_pending_p(100; build=2.0)
        CB._gram_trial_prepare!(p, tc, 8, t, (0.0, 100.0))
        for _ in 1:5
            PPol.record!(tc, :serial, 0.10)
            PPol.record!(tc, :pool, 0.05)
        end
        return tc, PPol.next_option(tc)
    end
    tc, route = verdict(99.0)   # about 1 step remains
    @test tc.hurdle[2] == 0.0
    @test route === :pool
    @test tc.recheck_at < typemax(Int)   # re-checks on the doubling schedule
end

# The GRAM site's trial, driven through the callback's path each step: prepare,
# then the route, then its whole-step sample (pool half the serial cost).
function drive_gram_trial!(tc, p, steps)
    for k in 1:steps
        CB._gram_trial_prepare!(p, tc, 8, Float64(k), (0.0, 1.0e6))
        route = PPol.next_option(tc)
        PPol.record!(tc, route, route === :pool ? 0.5 : 1.0)
    end
    return tc
end

gram_trial() = PPol.TimedChoice([:serial, :pool]; samples=32, warmup=1, block_lengths=8:24,
                                trim=0.03, seed=3)

@testset "an unbuilt pool's verdict is never re-checked" begin
    tc = gram_trial()
    drive_gram_trial!(tc, stub_pending_p(0; build=NaN), 400)
    @test tc.decision === :pool
    @test tc.hurdle[2] > 0
    @test tc.recheck_at == typemax(Int)
end

@testset "a built pool's trial reopens after recheck_at uses, with no hurdle" begin
    tc = gram_trial()
    p = stub_pending_p(0; build=2.0)
    steps = 0
    while tc.decision === nothing && steps < 400
        drive_gram_trial!(tc, p, 1)
        steps += 1
    end
    @test tc.decision === :pool
    wait = tc.recheck_at
    @test wait < typemax(Int)
    for k in 1:(wait - 1)
        CB._gram_trial_prepare!(p, tc, 8, Float64(steps + k), (0.0, 1.0e6))
        route = PPol.next_option(tc)
        PPol.record!(tc, route, route === :pool ? 0.5 : 1.0)
    end
    @test tc.decision === :pool
    CB._gram_trial_prepare!(p, tc, 8, Float64(steps + wait), (0.0, 1.0e6))
    PPol.next_option(tc)
    @test tc.decision === nothing
    @test tc.hurdle[2] == 0.0
end

end # module
