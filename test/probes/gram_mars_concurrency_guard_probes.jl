# Native probe: requires GRAM (Earth, Mars). Standalone:
#   julia --project=. test/probes/gram_mars_concurrency_guard_probes.jl
#
# Stock Mars-GRAM calls CSPICE on every update, so concurrent Mars instances abort the
# process. The guard keeps Mars on the process-wide lock, and out of the isolated pool,
# unless the library exports `gram_thread_safe_instances` (patched builds) or
# SPACEAGORA_GRAM_MARS_THREAD_SAFE_LIB=1 asserts the patch; other planets are never
# restricted.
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
    # Past the serialized first update, which takes the global lock whatever the scope.
    earth.first_update_pending[] = false
    mars.first_update_pending[] = false
    withenv("SPACEAGORA_GRAM_LOCK_SCOPE" => "model") do
        # Without the env var the library alone decides.
        patched = EM._gram_library_reports_thread_safe(mars.core)
        withenv("SPACEAGORA_GRAM_MARS_THREAD_SAFE_LIB" => nothing) do
            @test EM._gram_concurrent_instances_safe(earth)
            @test EM._gram_concurrent_instances_safe(mars) == patched
            @test EXT._gram_call_lock(earth) === earth.instance_lock
            # An unpatched library falls back to the global lock.
            @test (EXT._gram_call_lock(mars) === mars.instance_lock) == patched
        end
        withenv("SPACEAGORA_GRAM_MARS_THREAD_SAFE_LIB" => "1") do
            @test EM._gram_concurrent_instances_safe(mars)
            @test EXT._gram_call_lock(mars) === mars.instance_lock
        end
    end
    # The opt-out scope is global whatever the library carries.
    withenv("SPACEAGORA_GRAM_LOCK_SCOPE" => "global", "SPACEAGORA_GRAM_MARS_THREAD_SAFE_LIB" => "1") do
        @test EXT._gram_call_lock(mars) !== mars.instance_lock
    end
end
end
