using Test
using SpaceAGORA
const SEng = SpaceAGORA.SimulationEngine
const ε = SpaceAGORA.SimulationModel.ParallelCost.CALIBRATION_EPSILON

# Drive _rhs_calib_cached_verdict through the in-memory store directly: the
# question is the rule's arithmetic, not the sweep.
function _with_entry(f, entry)
    mktempdir() do dir
        withenv("SPACEAGORA_RHS_CALIBRATION_PATH" => joinpath(dir, "store.toml"),
                "SPACEAGORA_RHS_CALIBRATE" => "auto") do
            lock(SEng._rhs_calib_lock) do
                SEng._rhs_calib_loaded[] = true; SEng._rhs_calib_loaded_path[] = SEng._rhs_calib_path()
                empty!(SEng._rhs_calib_cache)
                SEng._rhs_calib_cache["sig"] = entry
            end
            try
                f()
            finally
                lock(SEng._rhs_calib_lock) do
                    empty!(SEng._rhs_calib_cache)
                    SEng._rhs_calib_loaded[] = false; SEng._rhs_calib_loaded_path[] = ""
                end
            end
        end
    end
end

_plan_entry(; sweep_ns, honoured_ns) = Dict{String, Any}(
    "mode" => "flat_constellation_effector_queue", "allotment" => 4, "scheduler" => "static",
    "elapsed_mean_ns" => 1.0e6, "sweep_ns" => sweep_ns, "honoured_ns" => honoured_ns)
_heur_entry(; sweep_ns, honoured_ns) = Dict{String, Any}(
    "mode" => SEng._CALIB_HEURISTIC_MODE, "allotment" => 1, "scheduler" => "auto",
    "elapsed_mean_ns" => 1.0e6, "sweep_ns" => sweep_ns, "honoured_ns" => honoured_ns)

@testset "a verdict is re-verified once the solve time run on it repays its sweep at share ε" begin
    @test ε == 0.05
    # sweep 0.2 s: due at 0.2 / 0.05 = 4 s of honoured solve time, not before.
    for make in (_plan_entry, _heur_entry)
        _with_entry(make(sweep_ns = 0.2e9, honoured_ns = 3.9e9)) do
            @test !SEng._rhs_calib_reverify_due("sig")
            @test SEng._rhs_calib_cached_verdict("sig") !== nothing
        end
        _with_entry(make(sweep_ns = 0.2e9, honoured_ns = 4.0e9)) do
            @test SEng._rhs_calib_reverify_due("sig")
            @test SEng._rhs_calib_cached_verdict("sig") === nothing
        end
    end
    _with_entry(_plan_entry(sweep_ns = 0.2e9, honoured_ns = 0.0)) do
        v = SEng._rhs_calib_cached_verdict("sig")
        @test v !== nothing && v !== :heuristic && v.allotment == 4
    end
    _with_entry(_heur_entry(sweep_ns = 0.2e9, honoured_ns = 0.0)) do
        @test SEng._rhs_calib_cached_verdict("sig") === :heuristic
    end
end

@testset "a short solve re-verifies on the same rule, only less often" begin
    # A 15 ms solve honoured 100 times has run 1.5 s: far below the 4 s a
    # 0.2 s sweep needs, so no solve-length threshold is involved.
    _with_entry(_heur_entry(sweep_ns = 0.2e9, honoured_ns = 100 * 15.0e6)) do
        @test SEng._rhs_calib_cached_verdict("sig") === :heuristic
    end
    _with_entry(_heur_entry(sweep_ns = 0.2e9, honoured_ns = 300 * 15.0e6)) do
        @test SEng._rhs_calib_cached_verdict("sig") === nothing
    end
end

@testset "a verdict whose sweep cost was never measured is re-verified; a forced calibration never honours one" begin
    _with_entry(_plan_entry(sweep_ns = 0.0, honoured_ns = 0.0)) do
        @test SEng._rhs_calib_cached_verdict("sig") === nothing
    end
    _with_entry(_plan_entry(sweep_ns = 0.2e9, honoured_ns = 0.0)) do
        withenv("SPACEAGORA_RHS_CALIBRATE" => "force") do
            @test SEng._rhs_calib_cached_verdict("sig") === nothing
        end
    end
end

@testset "a warm re-sweep lowers the stored sweep cost, so the next window is as short as the sweep" begin
    plan = SEng._make_calib_flat_plan(2, :static)
    _with_entry(_plan_entry(sweep_ns = 2.0e9, honoured_ns = 7.0e9)) do   # cold: compilation included
        SEng._rhs_calib_store!("sig", plan, 1.0e6; sweep_ns = 0.2e9)
        e = lock(SEng._rhs_calib_lock) do; SEng._rhs_calib_cache["sig"]; end
        @test e["sweep_ns"] == 0.2e9
        @test e["honoured_ns"] == 0.0
        e["honoured_ns"] = 4.0e9
        @test SEng._rhs_calib_reverify_due("sig")
        SEng._rhs_calib_store_heuristic!("sig", 1.0e6; sweep_ns = 0.1e9)
        e = lock(SEng._rhs_calib_lock) do; SEng._rhs_calib_cache["sig"]; end
        @test e["sweep_ns"] == 0.1e9 && e["honoured_ns"] == 0.0
    end
end

@testset "every sweep verdict is stored as it is: no vote counts, no flip to the heuristic" begin
    _with_entry(_plan_entry(sweep_ns = 0.2e9, honoured_ns = 0.0)) do
        # A different pin on the next sweep is a pin: each one carries its own 5% error bound.
        SEng._rhs_calib_store!("sig", SEng._make_calib_flat_plan(8, :static), 1.0e6; sweep_ns = 0.2e9)
        e = lock(SEng._rhs_calib_lock) do; SEng._rhs_calib_cache["sig"]; end
        @test e["mode"] == "flat_constellation_effector_queue" && e["allotment"] == 8
        @test !haskey(e, "plan_votes") && !haskey(e, "heuristic_votes")
        SEng._rhs_calib_store_heuristic!("sig", 1.0e6; sweep_ns = 0.2e9)
        e = lock(SEng._rhs_calib_lock) do; SEng._rhs_calib_cache["sig"]; end
        @test e["mode"] == SEng._CALIB_HEURISTIC_MODE && !haskey(e, "heuristic_votes")
    end
end
