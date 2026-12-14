# Native probe: requires GRAM (Earth, Mars). Standalone:
#   julia --project=. test/probes/gram_pool_worker_copy_probes.jl
#
# The isolated pool clones one freshly constructed model's native atmosphere
# (`copyAtmosphere_*`) instead of constructing every worker again. This checks the
# clone is the state a fresh construction has: along the same query sequence the
# clones, a construction-path model and a clone made from an advanced template
# return bit-identical densities, and advancing one clone does not move another.
module GRAMPoolWorkerCopyProbes
using Test, SpaceAGORA
if Base.find_package("GRAMSuite") === nothing
    pushfirst!(LOAD_PATH, joinpath(dirname(dirname(pathof(SpaceAGORA))), "data", "GRAMSuite.jl"))
end
using GRAMSuite

const SM = SpaceAGORA.SimulationModel
const EM = SM.EnvironmentModels

const MODELS = Dict(
    "earth" => seed -> EM.GRAMAtmosphereModel(planet_name="earth", seed=seed, gram_perturbation_scales=(1.0, 1.0, 1.0, 1.0),
        initial_time=SM.InitialTime(year=2020, month=1, day=1, hour=0, minute=0, second=0.0)),
    "mars" => seed -> EM.GRAMAtmosphereModel(planet_name="mars", seed=seed, gram_perturbation_scales=(1.0, 1.0, 1.0, 1.0), mars_map_year=2,
        initial_time=SM.InitialTime(year=2001, month=11, day=6, hour=19, minute=0, second=32.0)),
)

# Perturbed winds are a seeded random walk over the call history, so they expose any state the
# clone fails to carry (the default nominal winds would not).
# A short descending-then-ascending pass; the perturbed density depends on the call history.
sample(k) = (1e3 * (100.0 + 30.0 * abs(1.0 - 2.0 * (k - 1) / 59)), deg2rad(20.0 + 0.02 * (k - 1)),
    deg2rad(40.0 + 0.03 * (k - 1)), 0.5 * (k - 1))
sequence(m) = [EM._gram_point_density(m, sample(k)..., true) for k in 1:60]

@testset "GRAM pool workers cloned from a fresh model match fresh construction" begin
    @test Base.get_extension(SpaceAGORA, :SpaceAGORAGRAMSuiteExt) !== nothing
    withenv("SPACEAGORA_GRAM_WIND_MODE" => "perturbed", "SPACEAGORA_GRAM_STATIC_GRID" => "0") do
        for (planet, build) in sort(collect(MODELS); by=first)
            @testset "$planet" begin
                SpaceAGORA.TelemetryVerification._planet_from_name(planet)
                template = build(7)
                reference = sequence(deepcopy(template))          # construction path
                @test sequence(build(8)) != reference               # the sequence depends on the seed, so equality below is meaningful

                workers = EM._gram_pool_worker_models(template, 3)
                @test length(workers) == 3
                @test allunique(objectid.(getfield.(workers, :core)))
                @test sequence(workers[1]) == reference
                @test sequence(workers[3]) == reference            # clone after the first was advanced

                sequence(template)                                  # advance the template itself
                @test sequence(EM._gram_pool_worker_models(template, 2)[2]) == reference
            end
        end
    end
end
end
