using Test
using Random
using SpaceAGORA
include(joinpath(@__DIR__, "..", "..", "helpers", "withenv_plan.jl"))
const SEng = SpaceAGORA.SimulationEngine

@testset "a store written with the removed sweep_seeded field still loads and is rewritten without it" begin
    mktempdir() do dir
        path = joinpath(dir, "s.toml")
        write(path, """
        schema_version = 2
        [[calibrations]]
        signature = "old"
        mode = "heuristic"
        allotment = 1
        scheduler = "auto"
        sweep_ns = 1.0
        sweep_seeded = true
        """)
        withenv("SPACEAGORA_RHS_CALIBRATION_PATH" => path) do
            lock(SEng._rhs_calib_lock) do
                SEng._rhs_calib_loaded[] = false; SEng._rhs_calib_loaded_path[] = ""; empty!(SEng._rhs_calib_cache)
            end
            try
                SEng._rhs_calib_load!()
                @test SEng._rhs_calib_lookup("old") === :heuristic
                @test !haskey(SEng._rhs_calib_cache["old"], "sweep_seeded")
                SEng._rhs_calib_save!()
                @test !occursin("sweep_seeded", read(path, String))
            finally
                lock(SEng._rhs_calib_lock) do
                    empty!(SEng._rhs_calib_cache); SEng._rhs_calib_loaded[] = false; SEng._rhs_calib_loaded_path[] = ""
                end
            end
        end
    end
end

@testset "the final comparison's pair ratios round-trip through the store with their timings" begin
    plan = SEng._make_calib_flat_plan(2, :static)
    record(; pairs = 8) = SEng._rhs_sweep_timing_record(plan, 1.0e5, 10 * pairs, 0, false; pairs = pairs)
    mktempdir() do dir
        path = joinpath(dir, "s.toml")
        withenv("SPACEAGORA_RHS_CALIBRATION_PATH" => path) do
            reset_cache() = lock(SEng._rhs_calib_lock) do
                SEng._rhs_calib_loaded[] = false; SEng._rhs_calib_loaded_path[] = ""; empty!(SEng._rhs_calib_cache)
            end
            reset_cache()
            try
                SEng._rhs_calib_store_heuristic!("a", 1.0; sweep_ns = 1.0, timings = [record()],
                                                 pair_log_ratios = [-0.1, 0.02])
                # A verdict formed without a sweep carries the previous row's
                # timings, and the ratios that belong to them.
                SEng._rhs_calib_store_heuristic!("a", 1.0; sweep_ns = 1.0)
                # New timings without ratios replace the old pair data.
                SEng._rhs_calib_store_heuristic!("b", 1.0; sweep_ns = 1.0, timings = [record()],
                                                 pair_log_ratios = [0.5])
                SEng._rhs_calib_store_heuristic!("b", 1.0; sweep_ns = 1.0, timings = [record(pairs = 0)])
                SEng._rhs_calib_save!()
                reset_cache()
                SEng._rhs_calib_load!()
                a = SEng._rhs_calib_cache["a"]
                @test a["pair_log_ratios"] == [-0.1, 0.02]
                @test only(a["candidates"])["pairs"] == 8
                @test !haskey(SEng._rhs_calib_cache["b"], "pair_log_ratios")
                @test !haskey(only(SEng._rhs_calib_cache["b"]["candidates"]), "pairs")
            finally
                reset_cache()
            end
        end
    end
end

@testset "sweep_ns floor keeps max(new, previous), default off" begin
    f = SEng._rhs_stored_sweep_ns
    prev = Dict{String, Any}("sweep_ns" => 2.0e9)
    @test f(prev, 3.0e8, false) == 3.0e8
    @test f(prev, 3.0e8, true) == 2.0e9
    @test f(prev, 3.0e9, true) == 3.0e9
    @test f(nothing, 3.0e8, true) == 3.0e8
    @test f(Dict{String, Any}(), 3.0e8, true) == 3.0e8
    # unset: on under the adaptive policy, off otherwise; explicit values win both ways
    withenv_plan("SPACEAGORA_RHS_CALIBRATE_SWEEP_NS_FLOOR" => nothing) do
        @test SEng._rhs_calibrate_sweep_ns_floor()
    end
    withenv_plan("SPACEAGORA_RHS_CALIBRATE_SWEEP_NS_FLOOR" => nothing; adaptive = false) do
        @test !SEng._rhs_calibrate_sweep_ns_floor()
    end
    withenv_plan("SPACEAGORA_RHS_CALIBRATE_SWEEP_NS_FLOOR" => "0") do
        @test !SEng._rhs_calibrate_sweep_ns_floor()
    end
    withenv_plan("SPACEAGORA_RHS_CALIBRATE_SWEEP_NS_FLOOR" => "1"; adaptive = false) do
        @test SEng._rhs_calibrate_sweep_ns_floor()
    end
    # store path: second (cheap) sweep keeps the first sweep's sweep_ns when on
    sig = "sweepns_floor_test"
    plan = (mode = :flat, allotment = 2, scheduler = :static)
    for (flag, want) in (("0", 3.0e8), ("1", 2.0e9))
        withenv("SPACEAGORA_RHS_CALIBRATE_SWEEP_NS_FLOOR" => flag) do
            delete!(SEng._rhs_calib_cache, sig)
            SEng._rhs_calib_store!(sig, plan, 1.0; sweep_ns = 2.0e9)
            SEng._rhs_calib_store!(sig, plan, 1.0; sweep_ns = 3.0e8)
            @test SEng._rhs_calib_cache[sig]["sweep_ns"] == want
            delete!(SEng._rhs_calib_cache, sig)
        end
    end
end

@testset "A/B confirmation: sequential whole-solve pairs decided by the confidence interval" begin
    sig = "confirm_test"
    plan = (mode = :flat_constellation_effector_queue, allotment = 4, scheduler = :static)
    other = (mode = :flat_constellation_effector_queue, allotment = 8, scheduler = :static)
    rng = Random.Xoshiro(1)
    reset_cache() = lock(SEng._rhs_calib_lock) do
        SEng._rhs_calib_loaded[] = false; SEng._rhs_calib_loaded_path[] = ""
        empty!(SEng._rhs_calib_cache); empty!(SEng._rhs_confirm_state)
    end
    # A solve under confirmation: ask which arm runs, then report a wall time
    # that makes the pair's log(pin / heuristic) equal `r`.
    function run_solves!(rs, n_solves = 2 * length(rs))
        arms = Symbol[]
        pair = 0
        for i in 1:n_solves
            arm = SEng._rhs_confirm_begin!(sig)
            arm === nothing && break
            push!(arms, arm)
            isodd(i) && (pair += 1)
            ns = arm === :pin ? 1.0e6 * exp(rs[pair]) : 1.0e6
            lock(SEng._rhs_calib_lock) do
                SEng._rhs_confirm_sample!(sig, ns)
            end
        end
        return arms
    end
    phase() = SEng._rhs_confirm_phase(get(SEng._rhs_calib_cache[sig], "confirm_log_ratios", Float64[]))
    mktempdir() do dir
      withenv_plan("SPACEAGORA_RHS_CALIBRATION_PATH" => joinpath(dir, "s.toml")) do
        reset_cache()
        try
            # ABBA: pin, heuristic, heuristic, pin, ...
            SEng._rhs_calib_store!(sig, plan, 1.0; sweep_ns = 1.0e9)
            @test run_solves!(fill(0.0, 4)) ==
                  [:pin, :heuristic, :heuristic, :pin, :pin, :heuristic, :heuristic, :pin]
            reset_cache()

            # Eight pairs with the pin 10% faster and 1% noise: kept at the first look.
            SEng._rhs_calib_store!(sig, plan, 1.0; sweep_ns = 1.0e9)
            run_solves!(log(0.9) .+ 0.01 .* randn(rng, 8))
            @test length(SEng._rhs_calib_cache[sig]["confirm_log_ratios"]) == 8
            @test phase() === :kept
            @test SEng._rhs_calib_cache[sig]["mode"] == "flat_constellation_effector_queue"
            @test SEng._rhs_confirm_begin!(sig) === nothing          # kept: normal path
            # A re-sweep re-pinning the kept plan leaves the verdict; another pin starts over.
            SEng._rhs_calib_store!(sig, plan, 1.0)
            @test phase() === :kept
            SEng._rhs_calib_store!(sig, other, 1.0)   # two different pins: the heuristic
            @test SEng._rhs_calib_cache[sig]["mode"] == SEng._CALIB_HEURISTIC_MODE
            @test !haskey(SEng._rhs_calib_cache[sig], "confirm_log_ratios")
            reset_cache()

            # Eight pairs with the heuristic faster: demoted to the heuristic row.
            SEng._rhs_calib_store!(sig, plan, 1.0; sweep_ns = 1.0e9)
            run_solves!(log(1.1) .+ 0.01 .* randn(rng, 8))
            @test SEng._rhs_calib_cache[sig]["mode"] == SEng._CALIB_HEURISTIC_MODE
            @test SEng._rhs_calib_cache[sig]["sweep_ns"] == 1.0e9
            @test length(SEng._rhs_calib_cache[sig]["confirm_log_ratios"]) == 8
            @test SEng._rhs_confirm_begin!(sig) === nothing          # heuristic row skips the mechanism
            # The next process loads the heuristic row and does not confirm it again.
            SEng._rhs_calib_save!(); reset_cache(); SEng._rhs_calib_load!()
            @test SEng._rhs_confirm_begin!(sig) === nothing
            reset_cache()

            # Mixed signs: four pairs each way is undecided at the first look, so it goes on.
            SEng._rhs_calib_store!(sig, plan, 1.0; sweep_ns = 1.0e9)
            run_solves!(repeat([-0.1, 0.1], 4))
            @test phase() === :confirming
            @test SEng._rhs_confirm_begin!(sig) !== nothing
            reset_cache()

            # The ratios outlive the process; half a pair does not. After 3 pairs and one
            # solve of the 4th, a new process resumes at pair 4, which starts with the heuristic.
            SEng._rhs_calib_store!(sig, plan, 1.0; sweep_ns = 1.0e9)
            run_solves!([-0.1, -0.2, -0.1, 0.0], 7)
            ratios = copy(SEng._rhs_calib_cache[sig]["confirm_log_ratios"])
            @test length(ratios) == 3
            SEng._rhs_calib_save!(); reset_cache(); SEng._rhs_calib_load!()
            @test SEng._rhs_calib_cache[sig]["confirm_log_ratios"] == ratios
            @test SEng._rhs_confirm_begin!(sig) === :heuristic
            # Five more pairs reach the first look and settle it.
            reset_cache(); SEng._rhs_calib_load!()
            run_solves!(fill(-0.1, 5))
            @test length(SEng._rhs_calib_cache[sig]["confirm_log_ratios"]) == 8
            @test phase() === :kept
            reset_cache()

            # The real solve-end hook feeds the running arm.
            SEng._rhs_calib_store!(sig, plan, 1.0; sweep_ns = 1.0e9)
            @test SEng._rhs_confirm_begin!(sig) === :pin
            lock(SEng._rhs_calib_lock) do
                SEng._rhs_calib_solve_start[sig] = time_ns() - UInt64(1_000_000)
            end
            SEng._rhs_calib_record_solve_time!()
            @test SEng._rhs_confirm_state[sig].first_arm === :pin && SEng._rhs_confirm_state[sig].running === :none
        finally
            reset_cache()
        end
      end
    end
end

@testset "the confirmation phase is read from the ratios at the looks only" begin
    f = SEng._rhs_confirm_phase
    @test f(Float64[]) === :confirming
    @test f(fill(-0.1, 7)) === :confirming          # not a look
    @test f(fill(-0.1, 8)) === :kept
    @test f(fill(0.1, 8)) === :demoted
    @test f(fill(-0.03, 8)) === :kept               # a 3% gain below 0 still pins
    @test f(fill(0.0, 8)) === :demoted              # wholly above log(0.95): a certified tie
    @test f([fill(-0.1, 4); fill(0.1, 4)]) === :confirming
    @test f(repeat([-0.1, 0.1], 64)) === :demoted   # undecided after the last look
end
