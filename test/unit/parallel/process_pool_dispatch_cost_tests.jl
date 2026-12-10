using Test
using SpaceAGORA

# The mixed dispatcher's consumer bookkeeping, run against the `worker_runner`
# seam in one process, with no `Distributed` workers spawned.

const SCamp = SpaceAGORA.SimulationCampaigns

_in_process_worker = (f, index, seed) -> SCamp._run_monte_carlo_sample(f, index, seed)

@testset "ordinal_sink names the consumer, not just its class" begin
    seeds = collect(1:24)
    spec = SCamp.MonteCarloSpec(seeds = seeds, threads = 1)
    classes = fill(:unset, length(seeds))
    ordinals = zeros(Int, length(seeds))
    out = SCamp._run_monte_carlo_mixed(x -> x, seeds, spec, [2, 3], 2;
        class_sink = classes, ordinal_sink = ordinals,
        worker_runner = _in_process_worker)
    @test length(out) == length(seeds)
    @test all(c -> c in (:worker, :local), classes)
    # Two consumers per class, so every ordinal is one of them and every
    # sample has one.
    @test all(o -> 1 <= o <= 2, ordinals)
    single = SCamp._run_monte_carlo_mixed(x -> x, seeds, spec, [2], 1;
        ordinal_sink = zeros(Int, length(seeds)),
        worker_runner = _in_process_worker)
    @test length(single) == length(seeds)
    @test_throws ArgumentError SCamp._run_monte_carlo_mixed(
        x -> x, seeds, spec, [2], 1; ordinal_sink = zeros(Int, 3),
        worker_runner = _in_process_worker)
end
