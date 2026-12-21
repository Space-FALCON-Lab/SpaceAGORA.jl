using Test
using SpaceAGORA

const PP = SpaceAGORA.ParallelProfiles

@testset "thread pinning topology" begin
    @testset "linux order: SMT siblings non-adjacent, restricted set" begin
        # 4 cores, siblings are cpu i and i + 4, as on many Intel parts.
        map = Dict(i => (0, i % 4) for i in 0:7)
        @test PP._core_order(map, Set(0:7)) == [0, 1, 2, 3]
        # Core 0's first sibling is not allowed, so its second one stands in;
        # core 2 has no allowed CPU and is skipped.
        @test PP._core_order(map, Set([1, 3, 4, 5, 7])) == [4, 1, 3]
    end

    @testset "linux order: packages and NUMA nodes are contiguous" begin
        # Two packages, two nodes each; core ids repeat across packages.
        map = Dict{Int, Tuple{Int, Int}}()
        nodes = Dict{Int, Int}()
        for cpu in 0:7
            map[cpu] = (cpu < 4 ? 0 : 1, cpu % 2)   # cpus 0-3 pkg 0, 4-7 pkg 1
            nodes[cpu] = cpu ÷ 2                    # node 0..3
        end
        @test PP._core_order(map, Set(0:7), nodes) == [0, 1, 2, 3, 4, 5, 6, 7]
        # Node numbering interleaved with CPU numbering: node 0 comes first.
        map2 = Dict(cpu => (0, cpu ÷ 2) for cpu in 0:3)
        nodes2 = Dict(0 => 1, 1 => 0, 2 => 1, 3 => 0)
        @test PP._core_order(map2, Set(0:3), nodes2) == [1, 3, 0, 2]
    end

    @testset "windows masks" begin
        masks = UInt64[0x3, 0xC, 0x30, 0xC0]
        @test PP._cores_from_masks(masks, UInt64(0xFF)) == [0, 2, 4, 6]
        # Process restricted to CPUs 2..5: core 0 is out, core 3 is out.
        @test PP._cores_from_masks(masks, UInt64(0x3C)) == [2, 4]
        # A core whose lowest sibling is excluded still contributes the other.
        @test PP._cores_from_masks(masks, UInt64(0xA)) == [1, 3]
    end

    @testset "pinnable_cores on this machine" begin
        cores = PP.pinnable_cores()
        @test allunique(cores)
        Sys.islinux() && @test all(c -> c in PP.allowed_cpus(), cores)
        Sys.isapple() && @test isempty(cores)
    end
end
