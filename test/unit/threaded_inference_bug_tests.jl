module ThreadedInferenceBugTests
# Julia 1.12.0 through 1.12.4 compile badly under concurrent threaded inference
# (JuliaLang/julia#59861); SpaceAGORA warns at load on exactly those releases.
using Test
using SpaceAGORA

@testset "threaded inference bug version range" begin
    affected = SpaceAGORA._threaded_inference_bug
    @test all(affected, (v"1.12.0", v"1.12.1", v"1.12.4", v"1.12.0-rc1"))
    @test !any(affected, (v"1.12.5", v"1.12.7", v"1.13.0", v"1.11.7"))
end
end
