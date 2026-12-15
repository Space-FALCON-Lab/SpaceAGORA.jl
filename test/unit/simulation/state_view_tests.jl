module StateViewTests

# The solver holds the plain state vector and the simulation reads it through a
# StateView. The view must name the same entries as the ComponentVector it came
# from, write through to the solver's vector, and have a type that does not
# depend on the spacecraft count (the reason it exists).

using Test
using ComponentArrays
using SpaceAGORA.SimulationModel: StateView, state_layout, state_view, hook_state, solver_data

sv_spacecraft() = (pos=zeros(3), vel=zeros(3), mass=1.0, heat_loads=zeros(2))
sv_state(n; stations=0) = stations == 0 ? ComponentVector(sc=[sv_spacecraft() for _ in 1:n]) :
    ComponentVector(sc=[sv_spacecraft() for _ in 1:n], gs=[(received_bits=0.0, sent_bits=0.0) for _ in 1:stations])
sv_params(u0) = (state_layout=state_layout(u0),)

@testset "StateView" begin
    u0 = sv_state(3; stations=2)
    u0.sc[2].vel .= [4.0, 5.0, 6.0]
    u0.sc[3].heat_loads .= [7.0, 8.0]
    u0.gs[2].sent_bits = 9.0
    p = sv_params(u0)
    data = copy(getdata(u0))
    u = state_view(data, p)

    @testset "names the ComponentVector's entries" begin
        @test u isa StateView
        @test length(u.sc) == 3 && length(u.gs) == 2
        for i in 1:3
            @test u.sc[i] == u0.sc[i]
            @test propertynames(u.sc[i]) == propertynames(u0.sc[i])
        end
        @test u.gs[2].sent_bits == 9.0
        @test [s.mass for s in u.sc] == [1.0, 1.0, 1.0]
    end

    @testset "writes through to the solver's vector" begin
        u.sc[1].pos .= [1.0, 2.0, 3.0]
        u.gs[1].received_bits = 5.0
        @test data[1:3] == [1.0, 2.0, 3.0]
        @test data[3 * 9 + 1] == 5.0
        @test solver_data(u) === data
    end

    @testset "type does not depend on the spacecraft count" begin
        v1 = state_view(getdata(sv_state(1)), sv_params(sv_state(1)))
        v64 = state_view(getdata(sv_state(64)), sv_params(sv_state(64)))
        @test typeof(v1) === typeof(v64)
        @test typeof(v1.sc[1]) === typeof(v64.sc[64])
        @test_throws BoundsError v1.sc[2]
    end

    @testset "identity without a layout, idempotent with one" begin
        @test state_view(u0, (state_layout=nothing,)) === u0
        @test state_view(u, p) === u
        @test state_view(1.0e-8, p) === 1.0e-8
        @test getdata(state_view(u0, p)) === getdata(u0)
    end

    @testset "hooks receive the run's ComponentVector" begin
        cv = hook_state(data, p)
        @test typeof(cv) === typeof(u0)
        @test getdata(cv) === data
        @test cv.sc[1].pos == [1.0, 2.0, 3.0]
        @test hook_state(u0, p) === u0
    end

    @testset "copies keep the layout" begin
        c = copy(u)
        @test c isa StateView && c == u && solver_data(c) !== data
    end
end

end # module
