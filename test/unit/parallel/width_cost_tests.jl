module WidthCostTests

using Test
using SpaceAGORA

const PP = SpaceAGORA.SimulationModel.ParallelPolicy

@testset "region time is max(heaviest item, work / width) + start-and-join cost" begin
    # Even items: work divides across the width.
    @test PP.region_time_ns(800.0, 100.0, 4, 50.0) == 250.0
    # The heaviest item dominates: one 700 ns item in 800 ns of work gains
    # nothing past width 2.
    @test PP.region_time_ns(800.0, 700.0, 2, 10.0) == 710.0
    @test PP.region_time_ns(800.0, 700.0, 8, 10.0) == 710.0
    # Serial is the whole work, with no start-and-join cost.
    @test PP.region_time_ns(800.0, 700.0, 1, 0.0) == 800.0
end

@testset "candidate widths and the cost lookup" begin
    @test PP.candidate_widths(1) == [1]
    @test PP.candidate_widths(2) == [1, 2]
    @test PP.candidate_widths(8) == [1, 2, 4, 8]
    @test PP.candidate_widths(12) == [1, 2, 4, 8, 12]
    c = PP.WidthCost([2, 4, 12], [10.0, 20.0, 30.0], [110.0, 120.0, 130.0], 200_000)
    @test PP.start_join_cost_ns(c, 1) == 0.0
    @test PP.start_join_cost_ns(c, 4) == 20.0
    @test PP.start_join_cost_ns(c, 4; idle=true) == 120.0
    # Unmeasured width 8 takes the next wider width's cost.
    @test PP.start_join_cost_ns(c, 8) == 30.0
    @test PP.format_width_cost(c) == "2:10.0:110.0;4:20.0:120.0;12:30.0:130.0"
end

@testset "measured start-and-join costs" begin
    if Threads.nthreads() >= 2
        budget = min(Threads.nthreads(), 4)
        c = PP.with_policy_context() do
            PP.measure_width_costs(budget)
        end
        @test c.widths == filter(>(1), PP.candidate_widths(budget))
        @test all(isfinite, c.warm_ns) && all(>(0), c.warm_ns)
        @test all(isfinite, c.idle_ns)
        @test all(c.idle_ns .>= c.warm_ns)
        @test PP.start_join_cost_ns(c, 1) == 0.0
        # Cached per process and budget: the same object comes back.
        PP.with_policy_context() do
            @test PP.width_costs(budget) === PP.width_costs(budget)
        end
    else
        @test isempty(PP.measure_width_costs(1).widths)
    end
end

@testset "telemetry carries the table once a region needed it" begin
    PP.with_policy_context() do
        @test PP.policy_telemetry_snapshot().width_cost_table == ""
        work = PP.ItemWork()
        push!(work.mean_ns, 1e4)
        push!(work.max_ns, 1e4)
        PP.predicted_widths(work, 64, PP.effective_inner_thread_budget())
        table = PP.policy_telemetry_snapshot().width_cost_table
        @test table == PP.format_width_cost(PP.width_costs())
        if Threads.nthreads() >= 2
            @test startswith(table, "2:")
        end
    end
end

end
