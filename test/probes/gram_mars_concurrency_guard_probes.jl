# Native probe: requires GRAM (Earth, Mars). Standalone:
#   julia --project=. test/probes/gram_mars_concurrency_guard_probes.jl
#
# Stock Mars-GRAM calls CSPICE on every update, so concurrent Mars instances abort the
# process. The guard keeps Mars on the process-wide lock, and out of the isolated pool,
# until SPACEAGORA_GRAM_MARS_THREAD_SAFE_LIB=1 asserts the library carries the patch;
# other planets are never restricted.
module GRAMMarsConcurrencyGuardProbes
using Test, SpaceAGORA
if Base.find_package("GRAMSuite") === nothing
    pushfirst!(LOAD_PATH, joinpath(dirname(dirname(pathof(SpaceAGORA))), "data", "GRAMSuite.jl"))
end
using GRAMSuite

const SM = SpaceAGORA.SimulationModel
const EM = SM.EnvironmentModels
const EXT = Base.get_extension(SpaceAGORA, :SpaceAGORAGRAMSuiteExt)

const EARTH_TIME = SM.InitialTime(year=2020, month=1, day=1, hour=0, minute=0, second=0.0)
const MARS_TIME = SM.InitialTime(year=2001, month=11, day=6, hour=19, minute=0, second=32.0)

@testset "Mars concurrent-instance guard" begin
    @test EXT !== nothing
    earth = EM.GRAMAtmosphereModel(planet_name="earth", initial_time=EARTH_TIME)
    mars = EM.GRAMAtmosphereModel(planet_name="mars", initial_time=MARS_TIME)
    withenv("SPACEAGORA_GRAM_LOCK_SCOPE" => "model") do
        withenv("SPACEAGORA_GRAM_MARS_THREAD_SAFE_LIB" => nothing) do
            @test EM._gram_concurrent_instances_safe(earth)
            @test !EM._gram_concurrent_instances_safe(mars)
            @test EXT._gram_call_lock(earth) === earth.instance_lock
            @test EXT._gram_call_lock(mars) !== mars.instance_lock   # falls back to the global lock
        end
        withenv("SPACEAGORA_GRAM_MARS_THREAD_SAFE_LIB" => "1") do
            @test EM._gram_concurrent_instances_safe(mars)
            @test EXT._gram_call_lock(mars) === mars.instance_lock
        end
    end
    # The default lock scope is global whatever the library carries.
    withenv("SPACEAGORA_GRAM_LOCK_SCOPE" => nothing, "SPACEAGORA_GRAM_MARS_THREAD_SAFE_LIB" => "1") do
        @test EXT._gram_call_lock(mars) !== mars.instance_lock
    end
end
end
