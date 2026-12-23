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

@testset "best width: scales when even, stops at the heaviest item, stays serial when work is small" begin
    cost = w -> w <= 1 ? 0.0 : 100.0 * w
    @test PP.best_width(80_000.0, 1_000.0, [1, 2, 4, 8], cost) == 8
    # c(W) grows with W, so the widest width is not always the best.
    @test PP.best_width(1_200.0, 500.0, [1, 2, 4, 8], cost) == 2
    # Heaviest item is 70% of the work: width 2 is as fast as 8 and cheaper.
    @test PP.best_width(10_000.0, 7_000.0, [1, 2, 4, 8], cost) == 2
    # Less work than the cheapest start-and-join.
    @test PP.best_width(150.0, 100.0, [1, 2, 4, 8], cost) == 1
    # Ties go to the narrower width.
    @test PP.best_width(100.0, 100.0, [1, 2, 4], w -> 0.0) == 1
end

@testset "a width whose start-and-join cost reaches the best time cannot win" begin
    @test PP.cannot_win(500.0, 500.0)
    @test PP.cannot_win(900.0, 500.0)
    @test !PP.cannot_win(499.0, 500.0)
    # Consistent with the model: a pruned width's predicted time is never lower.
    @test PP.region_time_ns(10_000.0, 100.0, 16, 600.0) >= 600.0
end

@testset "candidate widths and the cost lookup" begin
    @test PP.candidate_widths(1) == [1]
    @test PP.candidate_widths(2) == [1, 2]
    @test PP.candidate_widths(8) == [1, 2, 4, 8]
    @test PP.candidate_widths(12) == [1, 2, 4, 8, 12]
    c = PP.WidthCost([2, 4, 12], [10.0, 20.0, 30.0], [110.0, 120.0, 130.0], 16_000_000)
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

@testset "telemetry carries the measured table" begin
    PP.with_policy_context() do
        @test PP.policy_telemetry_snapshot().width_cost_table == ""
        PP.record_width_cost!()
        table = PP.policy_telemetry_snapshot().width_cost_table
        @test table == PP.format_width_cost(PP.width_costs())
        if Threads.nthreads() >= 2
            @test startswith(table, "2:")
        end
    end
end

end
