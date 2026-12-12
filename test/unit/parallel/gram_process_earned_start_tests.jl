module GramProcessEarnedStartTests

# The GRAM process service under `auto` starts only when the run's projected
# remaining GRAM time repays its startup. No test here starts a worker: the
# start itself is a stub, and the callback's decision is driven with injected
# timings.

using Test
using SpaceAGORA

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

stub_p(batches) = (shared_buffers=(gram_batches_seen=Ref(batches),),)

function clean!()
    lock(CB._GRAM_PROCESS_LOCK) do
        empty!(CB._GRAM_PROCESS_STARTS)
        empty!(CB._GRAM_PROCESS_MEASURED_S)
        CB._GRAM_PROCESS_WIDTH[] = 0
    end
    PP.clear_density_service_failures!()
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
    ensure(width; constructor_kwargs) = (Threads.atomic_add!(calls, 1); sleep(0.2); [1])
    try
        tasks = fetch.([Threads.@spawn CB._gram_process_start!(recipe(), 3; ensure) for _ in 1:16])
        started = filter(!isnothing, tasks)
        @test length(started) == 1
        wait(only(started))
        @test calls[] == 1
        @test CB._gram_process_ready(recipe(), 3)
        @test haskey(CB._GRAM_PROCESS_MEASURED_S, 3)
        @test CB._GRAM_PROCESS_WIDTH[] == 3
        @test CB._gram_process_start!(recipe(), 3; ensure) === nothing   # ready is not restarted
    finally
        clean!()
    end
end

@testset "a failed start is remembered against the recipe" begin
    clean!()
    try
        t = CB._gram_process_start!(recipe(), 2; ensure=(w; constructor_kwargs) -> error("no workers"))
        wait(t)
        @test !CB._gram_process_ready(recipe(), 2)
        @test PP.density_service_failed(recipe())
    finally
        clean!()
    end
end

@testset "the callback starts the service only for a run that repays it" begin
    withenv("SPACEAGORA_GRAM_PROCESS_POOL" => "auto", "SPACEAGORA_GRAM_PROCESS_POOL_WORKERS" => "2",
            "SPACEAGORA_OUTER_PARALLEL_ACTIVE" => nothing) do
        clean!()
        width = CB._gram_process_width()
        startup = CB._gram_process_startup_estimate(width, false)
        started = Any[]
        start(r, w) = (push!(started, (r, w)); nothing)
        consider(trial, batches, t, t_end) = CB._gram_process_consider!(
            stub_p(batches), trial, model(), false, t, (0.0, t_end); start)
        try
            # 1 s batches, 100 done at t = 100: the remaining batches equal the
            # remaining mission seconds.
            consider(decided_trial(1.0), 100, 100.0, 100.0 + 3 * startup - 1)
            @test isempty(started)                                    # short run: no start
            consider(decided_trial(1.0), 100, 100.0, 100.0 + 3 * startup)
            @test length(started) == 1                                # exactly at the factor
            @test started[1] == (recipe(), width)

            empty!(started)
            consider(PPol.TimedChoice([:serial, :pool]), 100, 100.0, 1.0e6)
            @test isempty(started)                                    # trial undecided
            withenv("SPACEAGORA_GRAM_PROCESS_POOL" => "off") do
                consider(decided_trial(1.0), 100, 100.0, 1.0e6)
            end
            @test isempty(started)
            PP.record_density_service_failure!(recipe(), "test")
            consider(decided_trial(1.0), 100, 100.0, 1.0e6)
            @test isempty(started)
        finally
            clean!()
        end
    end
end

@testset "a ready service joins the trial against the decided route" begin
    withenv("SPACEAGORA_GRAM_PROCESS_POOL" => "auto", "SPACEAGORA_GRAM_PROCESS_POOL_WORKERS" => "2",
            "SPACEAGORA_OUTER_PARALLEL_ACTIVE" => nothing) do
        clean!()
        try
            lock(CB._GRAM_PROCESS_LOCK) do
                CB._GRAM_PROCESS_STARTS[(recipe(), CB._gram_process_width())] = true
            end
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

@testset "an unprojectable run declines the pool trial" begin
    tc = PPol.TimedChoice([:serial, :pool]; samples=5, warmup=2)
    CB._gram_trial_prepare!(stub_pending_p(0), tc, 8, 10.0, nothing)
    @test PPol.next_option(tc) === :serial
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

@testset "a built pool charges its measured build to the verdict" begin
    # Built in 2 s: the pool must save 6 s over the remaining 100 steps, 0.06 s each.
    function verdict(pool_step)
        tc = PPol.TimedChoice([:serial, :pool]; samples=5, warmup=0)
        p = stub_pending_p(100; build=2.0)
        CB._gram_trial_prepare!(p, tc, 8, 100.0, (0.0, 200.0))
        for _ in 1:5
            PPol.record!(tc, :serial, 0.10)
            PPol.record!(tc, :pool, pool_step)
        end
        return PPol.next_option(tc)
    end
    @test verdict(0.04) === :pool     # saves 0.06 s x 100 = 6 s
    @test verdict(0.05) === :serial   # a 50% win per step that never repays 6 s
end

end # module
