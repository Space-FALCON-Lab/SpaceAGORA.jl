module BenchmarkSupportTests
using Test
const REPO = normpath(joinpath(@__DIR__, "..", "..", ".."))
include(joinpath(REPO, "benchmarks", "studies", "performance_runtime_analysis", "measurement", "routing.jl"))
using .BenchmarkRouting

@testset "route partition preserves order, safety and caller state" begin
    selected = [(id=1, route=:process, safe=false),
                (id=2, route=:threads, safe=false),
                (id=3, route=:threads, safe=true),
                (id=4, route=:none, safe=true),
                (id=5, route=:process, safe=true),
                (id=6, route=:custom, safe=true)]
    original = copy(selected)
    environment = copy(ENV)
    decisions, safety_checks = Int[], Int[]
    result = partition_sweep_routes(selected;
        choose_route=case -> (push!(decisions, case.id); case.route),
        thread_safe=case -> (push!(safety_checks, case.id); case.safe))
    @test result.chosen_routes == [:process, :none, :threads, :none, :process, :custom]
    @test result.process_tasks == [(1, selected[1]), (5, selected[5])]
    @test eltype(result.process_tasks) == Tuple{Int, eltype(selected)}
    @test result.thread_indices == [3]
    @test result.serial_indices == [2, 4, 6]
    @test decisions == collect(1:6)
    @test safety_checks == [2, 3]
    @test selected == original
    @test ENV == environment
    empty = partition_sweep_routes(selected[1:0];
        choose_route=_ -> error("empty selection routed"),
        thread_safe=_ -> error("empty selection checked"))
    @test isempty(empty.chosen_routes)
    @test isempty(empty.process_tasks)
    @test isempty(empty.thread_indices)
    @test isempty(empty.serial_indices)
    @test_throws ErrorException partition_sweep_routes(selected;
        choose_route=_ -> error("route failure"), thread_safe=_ -> true)
    @test_throws ErrorException partition_sweep_routes(selected;
        choose_route=_ -> :threads, thread_safe=_ -> error("safety failure"))
    @test ENV == environment
end
end
