using Test
using SpaceAGORA

# The campaign runner as a user sees it: `run_monte_carlo` with
# trivial sample functions.
#
# Every campaign here is routed with a tuning whose pool is one worker, so the
# process route is never offered and no `Distributed` worker is ever spawned:
# these tests are about the campaign-level plan and the result's shape, none of
# which need a real pool. The
# mixed-dispatch path (pool workers beside coordinator slots) is exercised by
# the reduced-scale harness runs, which have one.

const SCamp = SpaceAGORA.SimulationCampaigns
const PPr = SpaceAGORA.ParallelProfiles

_feat(; samples) = SCamp.campaign_route_features(
    samples = samples, n_sats = 1, density_family = "exponential", mission_time_s = 3600.0)

# One worker means no pool: no :process route is offered.
_tuning() = PPr.OuterRouteTuning(process_max_workers = 1, process_workers_resident = 0,
                                 memory_aware = false, mixed_dispatch = false)

_campaign(f, seeds; kwargs...) = SCamp.run_monte_carlo(f, seeds; kwargs...)

@testset "a campaign runs every sample once, in seed order" begin
    seeds = collect(101:140)
    r = _campaign(x -> x * 2, seeds;
                    route_features = _feat(samples = length(seeds)), route_tuning = _tuning())
    @test length(r.samples) == length(seeds)
    @test [s.index for s in r.samples] == collect(1:length(seeds))
    @test [s.seed for s in r.samples] == seeds
    @test [s.value for s in r.samples] == seeds .* 2
    @test isempty(r.failed)
    @test r.elapsed_s >= 0.0
end

@testset "the result carries the plan the campaign ran" begin
    T = Base.Threads.nthreads()
    r = _campaign(identity, 1:32;
                    route_features = _feat(samples = 32),
                    route_tuning = _tuning())
    @test r.local_slots == 0        # no pool, so never mixed dispatch
    if T > 1
        @test r.route === :threads
        @test r.threads == min(32, T)
    else
        @test r.route === :none
        @test r.threads == 1
    end
    # A single sample is the serial plan on any machine.
    one = _campaign(identity, 1:1;
                      route_features = _feat(samples = 1),
                      route_tuning = _tuning())
    @test one.route === :none && one.threads == 1 && one.local_slots == 0
    @test length(one.samples) == 1
    # An empty campaign is still empty.
    @test isempty(_campaign(identity, Int[];
                              route_features = _feat(samples = 0),
                              route_tuning = _tuning()).samples)
end

@testset "nested under an outer split the campaign runs serially" begin
    r = SpaceAGORA.ParallelProfiles.with_forced_plan(; outer_active=true) do
        _campaign(identity, 1:12; route_features = _feat(samples = 12), route_tuning = _tuning())
    end
    @test r.route === :none
    @test r.threads == 1
    @test length(r.samples) == 12
end

@testset "sample failures are reported, not swallowed, and fail_fast still throws" begin
    f = x -> (x == 7 ? error("boom") : x)
    r = @test_logs (:warn, r"1 of 16 Monte Carlo samples failed.*boom") _campaign(
        f, 1:16; route_features = _feat(samples = 16), route_tuning = _tuning())
    @test length(r.failed) == 1
    @test r.failed[1].seed == 7
    @test length(r.successful) == 15
    @test_throws Exception _campaign(f, 1:16; fail_fast = true,
                                       route_features = _feat(samples = 16),
                                       route_tuning = _tuning())
end

@testset "the mixed dispatcher tags each sample with the class that ran it" begin
    # Without a pool only the local class appears,
    # which is enough to prove the tagging lines up with the sample indices.
    seeds = collect(1:12)
    spec = SCamp.MonteCarloSpec(seeds = seeds, threads = 1)
    sink = fill(:unset, length(seeds))
    taken = zeros(Float64, length(seeds))
    out = SCamp._run_monte_carlo_mixed(x -> x * 3, seeds, spec, Int[], 3;
                                       class_sink = sink, take_sink = taken)
    @test [s.value for s in out] == seeds .* 3
    @test all(c -> c === :local, sink)
    # Every sample was taken before it finished, and the bracket is its own.
    @test all(t -> t > 0.0, taken)
    for s in out
        @test s.finished_ns > taken[s.index]
        @test (s.finished_ns - taken[s.index]) / 1e9 >= s.elapsed_s * 0.9
    end
    @test_throws ArgumentError SCamp._run_monte_carlo_mixed(
        identity, seeds, spec, Int[], 2; take_sink = zeros(Float64, 3))
    # A sink of the wrong length is a caller bug, not a silently partial record.
    @test_throws ArgumentError SCamp._run_monte_carlo_mixed(
        identity, seeds, spec, Int[], 2; class_sink = fill(:unset, 3))
    # No sink: the plain dispatcher.
    @test [s.index for s in SCamp._run_monte_carlo_mixed(identity, seeds, spec, Int[], 2)] ==
        collect(1:12)
end

@testset "the mixed dispatcher with no sinks returns every sample, and fail_fast rethrows" begin
    seeds = collect(1:24)
    spec = SCamp.MonteCarloSpec(seeds = seeds, threads = 1)
    out = SCamp._run_monte_carlo_mixed(x -> x * 5, seeds, spec, Int[], 3)
    @test [s.index for s in out] == collect(1:24)
    @test [s.value for s in out] == seeds .* 5
    @test all(s -> s.success, out)
    # fail_fast still rethrows the first failure after the queue drains.
    specf = SCamp.MonteCarloSpec(seeds = seeds, threads = 1, fail_fast = true)
    @test_throws Exception SCamp._run_monte_carlo_mixed(
        x -> (x == 9 ? error("boom") : x), seeds, specf, Int[], 2)
end
