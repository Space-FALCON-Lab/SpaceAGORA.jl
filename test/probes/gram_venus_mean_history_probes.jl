# Native probe: requires GRAM (Venus, Earth, Mars). Standalone:
#   julia --project=. test/probes/gram_venus_mean_history_probes.jl
#
# Venus-GRAM's mean density at a point depends on where the instance was queried
# before, even with nominal winds. That is why a Venus run samples density once
# per step by default and why its instances cannot be pooled. This probe holds the
# measured case (data/raw/gram_multisat_20261209/scripts/probe_hist2.jl) and checks
# that the extension reports Venus, and only Venus, as history-dependent. If a
# GRAM release removes the dependence, the first testset fails and the Venus
# default should be revisited.
module GRAMVenusMeanHistoryProbes
using Test, SpaceAGORA
if Base.find_package("GRAMSuite") === nothing
    pushfirst!(LOAD_PATH, joinpath(dirname(dirname(pathof(SpaceAGORA))), "data", "GRAMSuite.jl"))
end
using GRAMSuite

const SM = SpaceAGORA.SimulationModel
const EM = SM.EnvironmentModels

const START = SM.InitialTime(year=2020, month=1, day=1, hour=0, minute=0, second=0.0)
query(model, state) = EM._gram_point_density(model, state..., true)

@testset "Venus-GRAM mean density depends on the previous query position" begin
    SpaceAGORA.TelemetryVerification._planet_from_name("venus")
    venus() = EM.GRAMAtmosphereModel(planet_name="venus", initial_time=START)
    target = (166660.69339559544, 0.24238993799949848, 0.790177690089179, 179.66776660482014)
    elsewhere = (189375.78071028524, 0.3809114222246395, 6.069888988580827, 1038.6131415221166)
    canonical = (150e3, 0.0, 0.0, 0.0)

    after_canonical = venus(); query(after_canonical, canonical)
    after_elsewhere = venus(); query(after_elsewhere, canonical); query(after_elsewhere, elsewhere)
    a, b = query(after_canonical, target), query(after_elsewhere, target)
    @test abs(a[1] - b[1]) / a[1] > 0.1          # measured 45%
    @test a[2] == b[2]                           # temperature does not move

    # The same model queried twice at one point is stable, so a once-per-step sample is a function of the step.
    @test query(after_canonical, target)[1] == a[1]
    @test EM.density_model_mean_history_dependent(after_canonical)
end

@testset "only Venus is reported as history-dependent in the mean" begin
    for (planet, history, start) in (("earth", false, START),
            ("mars", false, SM.InitialTime(year=2001, month=11, day=6, hour=19, minute=0, second=32.0)))
        SpaceAGORA.TelemetryVerification._planet_from_name(planet)
        model = EM.GRAMAtmosphereModel(planet_name=planet, initial_time=start)
        @test EM.density_model_mean_history_dependent(model) == history
    end
end
end
