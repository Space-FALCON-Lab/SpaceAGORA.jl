module GramThreadSafeCapabilityTests

# Mars instances may run concurrently only with a libGRAM that carries the
# patch for the per-update CSPICE call. A patched build says so by exporting
# `gram_thread_safe_instances`; the environment variable is the fallback.

using Test
using SpaceAGORA

const EM = SpaceAGORA.SimulationModel.EnvironmentModels

struct CapabilityCore
    planet_name::String
    gram::Any
end

# `core.gram._libgram()` is how the wrapper names its library; a closure stands
# in for the wrapper module.
fake_core(planet; path=Base.Libc.Libdl.dlpath("libjulia")) =
    CapabilityCore(planet, (; _libgram=() -> path))

const FLAG = "SPACEAGORA_GRAM_MARS_THREAD_SAFE_LIB"

@testset "Mars needs a library that reports thread safety, or the env var" begin
    mars = EM.GRAMAtmosphereModel(fake_core("Mars"))
    withenv(FLAG => nothing) do
        # libjulia does not export gram_thread_safe_instances.
        @test !EM._gram_concurrent_instances_safe(mars)
    end
    withenv(FLAG => "1") do
        @test EM._gram_concurrent_instances_safe(mars)
    end
end

@testset "a core without a usable library path falls back to the env var" begin
    for core in (CapabilityCore("Mars", nothing),
                 CapabilityCore("Mars", (; _libgram=() -> error("no library"))),
                 CapabilityCore("Mars", (; _libgram=() -> "/nonexistent/libGRAM.so")))
        mars = EM.GRAMAtmosphereModel(core)
        withenv(FLAG => nothing) do
            @test !EM._gram_concurrent_instances_safe(mars)
        end
        withenv(FLAG => "1") do
            @test EM._gram_concurrent_instances_safe(mars)
        end
    end
end

@testset "other planets need no proof" begin
    withenv(FLAG => nothing) do
        @test EM._gram_concurrent_instances_safe(EM.GRAMAtmosphereModel(fake_core("Earth")))
    end
end

end
