module ResetPolicyMemoryTests

using Test
using SpaceAGORA

const SE = SpaceAGORA.SimulationEngine
const PP = SpaceAGORA.SimulationModel.ParallelPolicy
const SC = SpaceAGORA.SimulationModel.SimulationCallbacks
const SCamp = SpaceAGORA.SimulationCampaigns

@testset "reset_policy_memory! forgets what the policy learned and keeps the machine" begin
    store = joinpath(mktempdir(), "rhs_calibration.toml")
    withenv("SPACEAGORA_RHS_CALIBRATION_PATH" => store) do
        # A verdict saved to the store and loaded back, as a previous process left it.
        SE._rhs_calib_load!()
        SE._rhs_calib_cache["old|verdict"] = Dict{String, Any}("mode" => "heuristic")
        SE._rhs_calib_save!()
        @test isfile(store)

        SE._rhs_confirm_state["old|verdict"] = SE._RhsConfirm(("", 1, "auto"), :none, :none, 0.0)
        SE._rhs_calib_solve_start["old|verdict"] = UInt64(1)
        SE._rhs_calib_solve_honoured["old|verdict"] = true
        SE._SPIN_BARRIER_CARRY[] = (key = (1, 1), arm = true, schedule = nothing)
        PP._width_cost_cache[4] = PP.WidthCost([2], [1.0], [2.0], 1)
        PP._global_policy_context[].solve_width_budget = 3
        SCamp._GC_DEBT[] = true
        SCamp._POOL_STARTUP_S[] = 7.0
        SCamp._POOL_RENT_S[] = 5.0
        SC._GRAM_PROCESS_MEASURED_S[4] = 9.0
        topology = SpaceAGORA.ParallelProfiles.machine_topology()

        SpaceAGORA.reset_policy_memory!()

        @test !isfile(store)
        @test isempty(SE._rhs_calib_cache)
        @test isempty(SE._rhs_confirm_state)
        @test isempty(SE._rhs_calib_solve_start)
        @test isempty(SE._rhs_calib_solve_honoured)
        @test SE._SPIN_BARRIER_CARRY[] === nothing
        @test isempty(PP._width_cost_cache)
        @test PP._global_policy_context[].solve_width_budget == 0
        @test !SCamp._GC_DEBT[]
        @test isnan(SCamp._POOL_STARTUP_S[])
        @test SCamp._POOL_RENT_S[] == 0.0
        @test isempty(SC._GRAM_PROCESS_MEASURED_S)

        # A save after the reset must not bring the old verdict back.
        SE._rhs_calib_load!()
        SE._rhs_calib_save!()
        SE._rhs_calib_cache["new|verdict"] = Dict{String, Any}("mode" => "heuristic")
        SE._rhs_calib_save!()
        empty!(SE._rhs_calib_cache)
        SE._rhs_calib_loaded[] = false
        SE._rhs_calib_load!()
        @test collect(keys(SE._rhs_calib_cache)) == ["new|verdict"]

        @test SpaceAGORA.ParallelProfiles._TOPOLOGY_CACHE[] === topology
    end
end

@testset "reset_policy_memory! leaves the default store alone and says so" begin
    # The default store lies under the working directory.
    cd(mktempdir()) do
        withenv("SPACEAGORA_RHS_CALIBRATION_PATH" => nothing) do
            store = SE._rhs_calib_path()
            @test_logs SpaceAGORA.reset_policy_memory!()
            mkpath(dirname(store))
            write(store, "a user's verdicts")
            @test_logs (:warn, r"left the default calibration store in place") SpaceAGORA.reset_policy_memory!()
            @test read(store, String) == "a user's verdicts"
        end
    end
end

end
