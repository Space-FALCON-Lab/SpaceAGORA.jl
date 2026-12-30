module InterlinkTests

using Test
using ComponentArrays
using OrdinaryDiffEq
using Random
using Serialization
using StaticArrays
include(joinpath(@__DIR__, "..", "..", "..", "examples", "gve_sma_interlinks.jl"))
using SpaceAGORA.SimulationModel.SchedulingPolicies: matching_workspace!
include(joinpath(@__DIR__, "..", "..", "helpers", "withenv_plan.jl"))

const SE = SpaceAGORA.SimulationEngine
const EP = SM.ExternalPropagation

edge_key(graph, edge) = map(v -> graph.vertices[v], graph.edges[edge])
state_bits(u) = reinterpret(UInt64, collect(ComponentArrays.getdata(u)))
semimajor_axis(state, mu) = inv(2 / norm(state.pos) - dot(state.vel, state.vel) / mu)
eccentricity(state, mu) = norm(cross(state.vel, cross(state.pos, state.vel)) / mu - state.pos / norm(state.pos))

function endpoint_fixture(; range=200e3)
    spacecraft = [SpacecraftModel(id=100 + index) for index in 1:2]
    state = ComponentVector(sc=[
        (pos=[7e6, 1000.0, 0.0], vel=[0.0, 7500.0, 0.0], mass=100.0,
            interlink_dv=zeros(3), interlink_delta_sma=0.0),
        (pos=[7e6, 0.0, 0.0], vel=[0.0, 7500.0, 0.0], mass=200.0,
            interlink_dv=zeros(3), interlink_delta_sma=0.0)])
    model = ConstellationInterLinkModel()
    key = register_allowed_link!(model, spacecraft, (1, 1), (2, 1);
        parameters=InterLinkParameters(; range))
    runtime = (args=(interlink_model=model, scheduling_policy_model=SchedulingPolicyModel(SemimajorAxisRatePolicy()),
        dynamics_model=(spacecraft=spacecraft,), environment_model=(planet=make_no_gram_planet(:earth),)),
        is_active=trues(2))
    return spacecraft, state, model, key, runtime
end

function continuous_laser_fixture!(derivative, state, parameters, time)
    derivative .= 0.0
    for satellite in eachindex(state.sc)
        derivative.sc[satellite].pos .= state.sc[satellite].vel
    end
    SE._apply_interlink_rhs!(derivative, state, parameters)
    return nothing
end

# `n` spacecraft in the layout of the GVE example, scaled up: spacecraft 1 in a
# lower orbit, linked to every other, so it sums many edges, and each further pair
# (3, 4), (5, 6), ... linked too, so the scheduler's matching selects several links.
# `effectors(planet)` is the dynamics stack and `link_for(edge)` the kind of each
# edge, numbered in registration order.
function hub_configuration(n; duration=20.0, effectors=planet -> (InverseSquaredGravityModel(),),
                           link_for=edge -> LaserMomentumLink(power_w=1_000.0 * (1 + edge % 3), magnification=100.0,
                               range_m=5e6))
    planet = make_no_gram_planet(:earth)
    spacecraft = map(1:n) do index
        bus = Link(root=true, m=index == 1 ? 227.0 : 454.0 - 10 * index)
        phase = index == 1 ? 0.0 : 0.018 * (iseven(index) ? 1 : -1) * (1 + index / 8)
        SpacecraftModel(root=bus, links=[bus], inertia_tensor=bus.inertia, id=index, n_terminal=n,
            initial_condition=InitialCondition(a=planet.Rp_e + (index == 1 ? 1000e3 : 1050e3), ν=rad2deg(phase)))
    end
    model = InterlinkModel()
    edge = 0
    for partner in 2:n
        register_link!(model, spacecraft, (1, partner), (partner, 1), link_for(edge += 1))
    end
    for first in 3:2:n-1
        register_link!(model, spacecraft, (first, 2), (first + 1, 2), link_for(edge += 1))
    end
    return SimulationConfiguration(
        simulation_settings=SimulationSettings(results=false, generate_plots=false),
        mission_configuration=MissionConfiguration(mission_type=MissionTime, mission_time=duration,
            orientation_sim=false, data_rate=10.0),
        environment_model=make_no_gram_environment(planet=planet),
        dynamics_model=DynamicsModel(spacecraft, effectors(planet)),
        guidance_model=GuidanceModel((), Float64[]),
        navigation_model=NavigationModel((), Float64[]),
        control_model=ControlModel((), Float64[]),
        initial_time=InitialTime(),
        integration_tolerances=IntegrationTolerances(reltol_orbit=1e-9, abstol_orbit=1e-11, dt_max_orbit=10.0),
        solver_config=SM.SolverConfig(solver_mode=:tsit5),
        interlink_model=model,
        scheduling_policy_model=SemimajorAxisRatePolicy())
end

# A link kind of a user's: the laser momentum force, and a record of the threads
# that evaluated it. `Declared` says whether it declares `PerSpacecraft`.
struct ProbeLink{Declared} <: SM.AbstractInterlink
    laser::LaserMomentumLink
    threads_seen::Vector{Bool}
end
ProbeLink{D}() where {D} = ProbeLink{D}(LaserMomentumLink(power_w=1_000.0, magnification=100.0, range_m=5e6),
    fill(false, Threads.maxthreadid()))
SpaceAGORA.link_range_m(link::ProbeLink) = link.laser.range_m
function SpaceAGORA.link_force(link::ProbeLink, a, b, ctx)
    link.threads_seen[Threads.threadid()] = true
    return SpaceAGORA.link_force(link.laser, a, b, ctx)
end
SM.SimulationCallbacks.concurrency(::ProbeLink{true}) = SM.SimulationCallbacks.PerSpacecraft()
threads_used(link) = count(link.threads_seen)

# A beam model of a user's, which is not known to be pure.
struct OwnBeam <: SM.AbstractLaserBeam end
SM.beam_force_factor(::OwnBeam, link, terminal_a, terminal_b, distance_m) = 1.0

# The run's route is fixed when it starts, so each route is a run made under its own forced plan.
run_on_route(args, rhs_mode) = SpaceAGORA.ParallelProfiles.with_forced_plan(; rhs_mode, rhs_width=4, trial=false) do
    run_simulation(args; return_solution=true)
end

# One derivative evaluation of the final state of a finished run on the route it ran
# on, with every link active, with the interlink term folded into the route or not,
# and spacecraft `inactive` (if any) switched off.
function evaluate_rhs(solution; folded, inactive=0)
    p, u = solution.prob.p, solution.u[end]
    du = zero(u)
    was_active, was_selected = copy(p.is_active), copy(p.args.interlink_model.graph.active)
    inactive == 0 || (p.is_active[inactive] = false)
    fill!(p.args.interlink_model.graph.active, true)
    p.shared_buffers.interlink_per_spacecraft[] = folded
    try
        SE._spacecraft_dynamics_dispatch!(du, u, p, solution.t[end])
    finally
        p.is_active .= was_active
        p.args.interlink_model.graph.active .= was_selected
    end
    return du
end

function with_settings(args; overrides...)
    settings = args.simulation_settings
    names = fieldnames(typeof(settings))
    fields = NamedTuple{names}(map(name -> getfield(settings, name), names))
    return SM.SimConfig._with_configuration(args;
        simulation_settings=SimulationSettings(; merge(fields, (; overrides...))...))
end

function exhaustive_matching_score(model, policy)
    best = zero(Rational{BigInt})
    scores = matching_workspace!(model, policy).score
    for mask in 0:((1 << length(scores)) - 1)
        used = Set{Tuple{Int, Int}}()
        total = zero(Rational{BigInt})
        valid = true
        for edge in eachindex(scores)
            mask & (1 << (edge - 1)) == 0 && continue
            key = edge_key(model.graph, edge)
            if !model.graph.available[edge] || scores[edge] <= 0 || any(in(used), key)
                valid = false
                break
            end
            union!(used, key)
            total += Rational{BigInt}(scores[edge])
        end
        valid && (best = max(best, total))
    end
    return best
end

struct InterlinkExternalOwner <: EP.AbstractExternalPropagator end
EP.external_spacecraft(::InterlinkExternalOwner) = [2]

withenv_plan("SPACEAGORA_RHS_CALIBRATE" => "off", "SPACEAGORA_RHS_IDENTIFY" => "0", "SPACEAGORA_VISUALIZATION" => "0"; rhs_mode=:serial) do
@testset "Constellation graph and laser interlink integration" begin
    @testset "Public API and configuration compatibility" begin
        @test SpaceAGORA.InterLinkParameters === SM.InterLinkParameters
        @test SpaceAGORA.schedule_interlinks! === SM.schedule_interlinks!
        spacecraft = SpacecraftModel(n_terminal=2, battery_energy_index=75, tempurature_index=40)
        copied = SE._without_gnc(spacecraft)
        @test copied.n_terminal == 2
        @test copied.battery_energy_index == 75.0
        @test copied.tempurature_index == 40.0
        @test copied.attachments === spacecraft.attachments
        old_fields = fieldnames(SpacecraftModel)[1:findfirst(==(:attachments), fieldnames(SpacecraftModel))]
        positional = SpacecraftModel((getfield(spacecraft, field) for field in old_fields)...)
        @test positional.n_terminal == 1
        @test positional.battery_energy_index == positional.tempurature_index == 100.0
        @test SpacecraftModel(n_terminal=0).n_terminal == 0
        @test_throws ArgumentError SpacecraftModel(n_terminal=-1)
        @test_throws ArgumentError SpacecraftModel(battery_energy_index=101)
        @test_throws ArgumentError SpacecraftModel(tempurature_index=NaN)

        args = gve_sma_configuration(duration=20.0)
        cloned = SM.SimConfig._with_configuration(args; solver_config=SM.SolverConfig(solver_mode=:dp8))
        @test cloned.interlink_model === args.interlink_model
        @test cloned.scheduling_policy_model === args.scheduling_policy_model
        legacy = SimulationConfiguration((getfield(args, field) for field in fieldnames(typeof(args))[1:12])...)
        @test legacy.interlink_model === nothing
        # A run with interlinks has the two interlink states under their 0.6.0 names,
        # and only those; a run without has neither.
        linked_names = propertynames(SE.build_initial_conditions(args).sc[1])
        @test :interlink_dv in linked_names && :interlink_delta_sma in linked_names
        @test !(:laser_dv in linked_names) && !(:laser_delta_sma in linked_names)
        plain_names = propertynames(SE.build_initial_conditions(legacy).sc[1])
        @test !any(name -> name in plain_names, (:interlink_dv, :interlink_delta_sma, :laser_dv, :laser_delta_sma))
        @test legacy.scheduling_policy_model !== SimulationConfiguration(
            environment_model=args.environment_model, dynamics_model=args.dynamics_model,
            initial_time=args.initial_time).scheduling_policy_model
        @test SE._config_has_cross_satellite_coupling(args)
        @test !SE._config_has_cross_satellite_coupling(legacy)
    end

    @testset "Indexed registration and availability" begin
        spacecraft = [SpacecraftModel(id=100 + i, n_terminal=2) for i in 1:4]
        model = ConstellationInterLinkModel(forbidden_pairs=[(4, 2)])
        graph = model.graph
        first_key = @inferred register_allowed_link!(model, spacecraft, (4, 2), (2, 1);
            parameters=InterLinkParameters(P=12.0, B=3.0, range=10.0))
        second_key = register_allowed_link!(model, spacecraft, (1, 2), (2, 1);
            parameters=InterLinkParameters(P=24.0, B=5.0, range=20.0))
        @test graph.vertices == [(2, 1), (4, 2), (1, 2)]
        @test graph.edges == [(1, 2), (3, 1)]
        @test graph.vertex_neighbors == [[2, 1], [1], [2]]
        @test graph.satellite_edges == [[2], [1, 2], Int[], [1]]
        @test graph.edge_index_lookup == Dict(first_key => 1, second_key => 2)
        @test graph.available == graph.active == [false, false]
        @test [p.P for p in graph.edge_properties] == [12.0, 24.0]
        @test !hasproperty(graph, :score)
        snapshot = deepcopy(graph)
        @test_throws ArgumentError register_allowed_link!(model, spacecraft, reverse(first_key)...)
        @test_throws ArgumentError register_allowed_link!(model, spacecraft, (1, 3), (4, 1))
        @test_throws ArgumentError register_allowed_link!(model, spacecraft, (1, 1), (1, 2))
        @test_throws ArgumentError register_allowed_link!(model, spacecraft, (0, 1), (4, 1))
        @test all(getfield(graph, field) == getfield(snapshot, field) for field in fieldnames(InterLinkGraph))
        for parameters in ((P=-1,), (B=0,), (range=0,), (P=Inf,), (range=NaN,))
            @test_throws ArgumentError InterLinkParameters(; parameters...)
        end
        @test_throws ArgumentError ConstellationInterLinkModel(constellation_link_type=:invalid)
        state = (sc=[(pos=[Float64(i), 0.0, 0.0],) for i in 1:4],)
        @test update_availability!(model, spacecraft, state) == [false, true]
        available = update_availability!(model, spacecraft, state)
        available[2] = false
        @test graph.available[2]
        empty!(model.forbidden_pairs)
        @test update_availability!(model, spacecraft, state) == [true, true]
        @test update_availability!(model, spacecraft, state; is_active=[true, true, true, false]) == [false, true]
        for (position, expected) in ((2.0, false), (12.0, true), (nextfloat(12.0), false))
            state.sc[4].pos[1] = position
            @test update_availability!(model, spacecraft, state)[1] == expected
        end
        spacecraft[1].battery_energy_index = 0.0
        spacecraft[2].tempurature_index = 0.0
        @test update_availability!(model, spacecraft, state)[2]
        @test isempty(update_availability!(ConstellationInterLinkModel(), spacecraft, state))
    end

    @testset "Exact tree and cyclic terminal matching" begin
        spacecraft = [SpacecraftModel(n_terminal=2) for _ in 1:5]
        model = ConstellationInterLinkModel()
        policy = SchedulingPolicyModel(SemimajorAxisRatePolicy())
        central = register_allowed_link!(model, spacecraft, (1, 1), (2, 1))
        left = register_allowed_link!(model, spacecraft, (1, 1), (3, 1))
        right = register_allowed_link!(model, spacecraft, (2, 1), (4, 1))
        fill!(model.graph.available, true)
        work = matching_workspace!(model, policy)
        work.score .= [10.0, 6.0, 6.0]
        @test select_interlinks!(model, policy) == [left, right]
        @test model.graph.active == [false, true, true]
        for scale in (1.0, 1e-20, floatmin(Float64))
            work.score .= [2 * scale, scale, nextfloat(scale)]
            @test select_interlinks!(model, policy) == [left, right]
            work.score[3] = prevfloat(scale)
            @test select_interlinks!(model, policy) == [central]
        end
        work.score .= [10.0, 6.0, 6.0]
        copied_model, copied_policy = deepcopy((model, policy))
        @test copied_policy.matching.graph === copied_model.graph
        @test copied_policy.matching.graph !== model.graph
        @test select_interlinks!(copied_model, copied_policy) == [left, right]
        extra = register_allowed_link!(model, spacecraft, (1, 2), (5, 1))
        @test matching_workspace!(model, policy).score == [10.0, 6.0, 6.0, 0.0]
        model.graph.available[end] = true
        matching_workspace!(model, policy).score[end] = 1.0
        @test select_interlinks!(model, policy) == sort([left, right, extra])
        @test isempty(select_interlinks!(model, SchedulingPolicyModel(SemimajorAxisRatePolicy())))

        triangle = ConstellationInterLinkModel()
        for (i, j) in ((1, 2), (2, 3), (1, 3))
            register_allowed_link!(triangle, spacecraft, (i, 1), (j, 1))
        end
        fill!(triangle.graph.available, true)
        triangle_policy = SchedulingPolicyModel(SemimajorAxisRatePolicy())
        matching_workspace!(triangle, triangle_policy).score .= [3.0, 2.0, 1.0]
        if Base.get_extension(SpaceAGORA, :SpaceAGORAPythonCallExt) === nothing
            triangle.graph.active .= [false, true, false]
            previous_active = copy(triangle.graph.active)
            missing_backend = try
                select_interlinks!(triangle, triangle_policy)
                nothing
            catch err
                err
            end
            @test missing_backend isa ArgumentError
            @test occursin("using PythonCall", sprint(showerror, missing_backend))
            @test occursin("NetworkX", sprint(showerror, missing_backend))
            @test triangle.graph.active == previous_active
        else
            @test select_interlinks!(triangle, triangle_policy) == [((1, 1), (2, 1))]
        end
        triangle.graph.available[1] = false
        @test select_interlinks!(triangle, triangle_policy) == [((2, 1), (3, 1))]
        @test !any(triangle_policy.matching.cyclic)

        # Directed links both ways between the same two terminals share both
        # terminals: only the higher-scoring is a candidate, the first in endpoint
        # order on a tie, so the pair stays a tree and needs no optional backend.
        two_way = InterlinkModel()
        beam = PowerBeamLink(power_w=1.0, range_m=1.0)
        backward = register_link!(two_way, spacecraft, (2, 1), (1, 1), beam)
        forward = register_link!(two_way, spacecraft, (1, 1), (2, 1), beam)
        fill!(two_way.graph.available, true)
        two_way_policy = SchedulingPolicyModel(PowerDeliveryPolicy())
        for (scores, expected) in (([3.0, 1.0], backward), ([1.0, 3.0], forward), ([2.0, 2.0], forward))
            matching_workspace!(two_way, two_way_policy).score .= scores
            @test select_interlinks!(two_way, two_way_policy) == [expected]
            @test !any(two_way_policy.matching.cyclic)
        end


    end

    @testset "Forces and GVE policies" begin
        spacecraft, state, model, key, runtime = endpoint_fixture()
        mu = runtime.args.environment_model.planet.μ
        parameters = model.graph.edge_properties[1]
        first_force = force_on_endpoint(state.sc[1], state.sc[2], parameters)
        second_force = force_on_endpoint(state.sc[2], state.sc[1], parameters)
        @test first_force == -second_force
        @test norm(first_force) ≈ parameters.B * parameters.P / 299_792_458.0
        @test iszero(force_on_endpoint(state.sc[1], state.sc[1], parameters))
        @test iszero(laser_force_on_spacecraft(model, state, 1))
        update_availability!(model, spacecraft, state)
        rates = [2 * semimajor_axis(state.sc[i], mu)^2 / mu *
            dot(state.sc[i].vel, i == 1 ? first_force : second_force) / state.sc[i].mass for i in 1:2]
        for (policy, expected) in (
            (SchedulingPolicyModel(SemimajorAxisRatePolicy()), rates[1]),
            (SchedulingPolicyModel(SemimajorAxisRatePolicy(targets=2)), rates[2]),
            (SchedulingPolicyModel(SemimajorAxisRatePolicy(targets=:both)), sum(rates)),
            (SchedulingPolicyModel(SemimajorAxisRatePolicy(targets=[2, 1])), sum(rates)),
            (SchedulingPolicyModel(SemimajorAxisRatePolicy(targets=:lower_index)), rates[1]),
        )
            score_candidates!(model, policy, state, mu; candidate_force=force_on_endpoint)
            @test only(matching_workspace!(model, policy).score) ≈ expected
        end
        eccentric_policy = SchedulingPolicyModel(EccentricityRatePolicy())
        score_candidates!(model, eccentric_policy, state, mu; candidate_force=force_on_endpoint)
        plus, minus = copy(state.sc[1]), copy(state.sc[1])
        plus.vel .+= first_force / plus.mass
        minus.vel .-= first_force / minus.mass
        @test isapprox(only(eccentric_policy.matching.score),
            (eccentricity(plus, mu) - eccentricity(minus, mu)) / 2; rtol=1e-5, atol=1e-14)
        for targets in (Int[], [0], [1, 1])
            @test_throws ArgumentError SemimajorAxisRatePolicy(targets=targets)
        end
        @test_throws ArgumentError SchedulingPolicyModel(:invalid)
        @test_throws ArgumentError EccentricityRatePolicy(targets=[1])
        @test_throws ArgumentError score_candidates!(model, SchedulingPolicyModel(SemimajorAxisRatePolicy(targets=[3])),
            state, mu; candidate_force=force_on_endpoint)
        @test_throws ArgumentError score_candidates!(model, SchedulingPolicyModel(SemimajorAxisRatePolicy()),
            state, 0.0; candidate_force=force_on_endpoint)
        @test schedule_interlinks!(model, runtime.args.scheduling_policy_model, spacecraft, state, mu;
            candidate_force=force_on_endpoint) == [key]
        derivative = zero(state)
        SE._apply_interlink_rhs!(derivative, state, runtime)
        @test derivative.sc[1].interlink_dv ≈ first_force / state.sc[1].mass
        @test derivative.sc[1].vel == derivative.sc[1].interlink_dv
        @test derivative.sc[1].interlink_delta_sma ≈ rates[1]
        @test state.sc[1].mass * derivative.sc[1].vel + state.sc[2].mass * derivative.sc[2].vel ≈ zeros(3)
        state.sc[2].pos[3] = 1000.0
        @test laser_force_on_spacecraft(model, state, 1) != first_force
        runtime.is_active[2] = false
        @test isempty(schedule_interlinks!(model, runtime.args.scheduling_policy_model, spacecraft, state, mu;
            candidate_force=force_on_endpoint, is_active=runtime.is_active))
        @test iszero(laser_force_on_spacecraft(model, state, 1))
    end

    @testset "Inactive endpoints invalidate held forces immediately" begin
        spacecraft, state, model, key, runtime = endpoint_fixture()
        model.graph.active .= true
        for activity in ([true, false], [false, true], [false, false])
            runtime.is_active .= activity
            derivative = zero(state)
            SE._apply_interlink_rhs!(derivative, state, runtime)
            @test all(iszero(sc.vel) for sc in derivative.sc)
            @test all(iszero(sc.interlink_dv) for sc in derivative.sc)
            @test all(iszero(sc.interlink_delta_sma) for sc in derivative.sc)
            @test model.graph.active == [true] # RHS never reschedules a trial state.
        end
    end

    @testset "Continuous positions and switching cache refresh" begin
        spacecraft, state, model, key, runtime = endpoint_fixture(range=1000.5)
        state.sc[1].vel[2] = 1.0
        state.sc[2].vel[2] = 0.0
        problem = ODEProblem(continuous_laser_fixture!, state, (0.0, 2.0), runtime;
            callback=interlink_scheduler_callback(candidate_force=force_on_endpoint))
        solution = solve(problem, Tsit5(); adaptive=false, dt=1.0)
        @test [sample.time for sample in model.history] == [0.0, 1.0, 2.0]
        @test model.history[1].active == [key]
        @test all(isempty(sample.active) for sample in model.history[2:end])
        for index in 1:2
            acceleration = force_on_endpoint(state.sc[index], state.sc[3 - index],
                model.graph.edge_properties[1]) / state.sc[index].mass
            @test isapprox(solution.u[end].sc[index].vel, state.sc[index].vel + acceleration; atol=1e-10, rtol=0)
            @test isapprox(solution.u[end].sc[index].pos, state.sc[index].pos + 2 * state.sc[index].vel + 1.5 * acceleration; atol=1e-9, rtol=0)
            @test isapprox(solution.u[end].sc[index].interlink_dv, acceleration; atol=1e-12, rtol=0)
        end
    end

    @testset "Engine, RHS routes, isolation and rejected trials" begin
        args = gve_sma_configuration(duration=20.0)
        solution = run_simulation(args; return_solution=true)
        model = solution.prob.p.args.interlink_model
        policy = solution.prob.p.args.scheduling_policy_model
        @test solution.t[end] == 20.0
        @test all(isfinite, solution.u[end])
        @test !isempty(model.history[1].active)
        @test length(model.history) == solution.stats.naccept + 1
        @test solution.prob.f.jac_prototype === nothing
        @test isempty(args.interlink_model.history)
        @test args.scheduling_policy_model.matching === nothing
        @test policy.matching.graph === model.graph
        @test !any(args.interlink_model.graph.active)
        history_before = [(sample.time, copy(sample.active)) for sample in model.history]
        flags_before = (copy(model.graph.available), copy(model.graph.active), copy(policy.matching.score))
        state_before = copy(solution.u[end])
        for time in (10.0, 2.0, 19.0)
            SE.spacecraft_dynamics!(similar(state_before), state_before, solution.prob.p, time)
        end
        @test state_before == solution.u[end]
        @test [(sample.time, sample.active) for sample in model.history] == history_before
        @test (model.graph.available, model.graph.active, policy.matching.score) == flags_before
        for (mode, expected) in (("satellite", :satellite_batch), ("flat", :flat_constellation_effector_queue))
            routed = SpaceAGORA.ParallelProfiles.with_forced_plan(; rhs_mode=plan_rhs_mode(mode)) do
                run_simulation(args; return_solution=true)
            end
            p = routed.prob.p
            @test SE._rhs_execution_plan(p.args, p, p.args.dynamics_model.dynamic_effectors, 3).mode == expected
            @test isapprox(routed.u[end], solution.u[end]; rtol=1e-12, atol=1e-8)
            @test any(!iszero(sc.interlink_delta_sma) for sc in routed.u[end].sc)
        end
        stiff_args = SM.SimConfig._with_configuration(args; solver_config=SM.SolverConfig(solver_mode=:rodas5p))
        stiff = run_simulation(stiff_args; return_solution=true)
        @test stiff.prob.f.jac_prototype === nothing
        @test isapprox(stiff.u[end], solution.u[end]; rtol=1e-8, atol=1e-5)
        orientation_args = SM.SimConfig._with_configuration(args;
            mission_configuration=MissionConfiguration(mission_type=MissionTime, mission_time=20.0,
                orientation_sim=true, data_rate=10.0))
        oriented = run_simulation(orientation_args; return_solution=true)
        for i in 1:3
            @test norm(oriented.u[end].sc[i].q) ≈ 1.0
            @test isapprox(oriented.u[end].sc[i].pos, solution.u[end].sc[i].pos; atol=1e-6, rtol=1e-12)
            @test isapprox(oriented.u[end].sc[i].interlink_dv, solution.u[end].sc[i].interlink_dv; atol=1e-10)
        end
        problem = deepcopy(solution.prob)
        empty!(problem.p.args.interlink_model.history)
        rejected = solve(problem, Tsit5(); dt=20.0, dtmax=20.0, reltol=1e-13, abstol=1e-13)
        rejected_history = rejected.prob.p.args.interlink_model.history
        @test rejected.stats.nreject > 0
        @test length(rejected_history) == rejected.stats.naccept + 1
        @test all(diff([sample.time for sample in rejected_history]) .> 0)
        reference_problem = deepcopy(solution.prob)
        empty!(reference_problem.p.args.interlink_model.history)
        reference = solve(reference_problem, Tsit5(); dt=0.1, dtmax=0.25, reltol=1e-13, abstol=1e-13)
        for index in 1:3
            @test isapprox(rejected.u[end].sc[index].interlink_dv, reference.u[end].sc[index].interlink_dv; atol=1e-9)
            @test isapprox(rejected.u[end].sc[index].interlink_delta_sma, reference.u[end].sc[index].interlink_delta_sma; atol=1e-6)
        end
        baseline_args = gve_sma_configuration(duration=20.0, with_interlinks=false)
        baseline = run_simulation(baseline_args; return_solution=true)
        zero_power = run_simulation(gve_sma_configuration(duration=20.0, power=0.0); return_solution=true)
        interlink_fields = (:interlink_dv, :interlink_delta_sma, :laser_dv, :laser_delta_sma)
        @test hasproperty(zero_power.u[end].sc[1], :interlink_dv) && hasproperty(zero_power.u[end].sc[1], :interlink_delta_sma)
        @test !any(name -> hasproperty(baseline.u[end].sc[1], name), interlink_fields)
        # The new fields, then their aliases, in a run with interlinks; none without.
        @test [field.name for field in default_save_fields(args) if field.name in interlink_fields] == collect(interlink_fields)
        @test !any(field -> field.name in interlink_fields, default_save_fields(baseline_args))
        for i in 1:3
            @test isapprox(baseline.u[end].sc[i].pos, zero_power.u[end].sc[i].pos; atol=1e-6, rtol=1e-12)
            @test iszero(zero_power.u[end].sc[i].interlink_dv)
            @test iszero(zero_power.u[end].sc[i].interlink_delta_sma)
        end
        run_simulation(args; isolate_state=false)
        first_history = [(sample.time, copy(sample.active)) for sample in args.interlink_model.history]
        run_simulation(args; isolate_state=false)
        @test first_history == [(sample.time, sample.active) for sample in args.interlink_model.history]
    end

    @testset "Threaded interlink pass equals the serial one bit for bit" begin
        # One spacecraft per worker, so this small constellation takes the flat route's threaded paths.
        withenv("SPACEAGORA_HARMONICS_FLAT_MIN_SATS_PER_WORKER" => "1") do
            gravity_file = joinpath(pkgdir(SpaceAGORA), "data", "planets", "gravity", "EarthGGM05C.csv")
            # The three flat paths: batchable effectors only, a harmonics pre-pass that carries the
            # assembly, and the generic assembly region.
            stacks = ("batchable only" => planet -> (InverseSquaredGravityModel(),),
                "harmonics pre-pass" => planet -> (InverseSquaredGravityModel(), GravitationalHarmonicsModel(4, 4, gravity_file, planet)),
                "generic assembly" => planet -> (InverseSquaredGravityModel(gravity_gradient=true),))
            beam = GaussianBeam(1.55e-6, 0.05, 0.1)
            kinds = ("laser momentum" => edge -> LaserMomentumLink(power_w=1_000.0 * (1 + edge % 3),
                    magnification=100.0, range_m=5e6),
                "laser beam" => edge -> LaserBeamLink(power_w=1_000.0 * (1 + edge % 3), magnification=100.0,
                    range_m=5e6, beam=edge % 2 == 0 ? beam : nothing))
            for (stack_name, effectors) in stacks, (kind_name, link_for) in kinds
                @testset "$stack_name, $kind_name" begin
                    args = hub_configuration(16; duration=10.0, effectors, link_for)
                    serial = run_on_route(args, :serial)
                    @test any(!iszero(sc.interlink_delta_sma) for sc in serial.u[end].sc)
                    for rhs_mode in (:satellite_batch, :flat_constellation_effector_queue)
                        threaded = run_on_route(args, rhs_mode)
                        @test state_bits(threaded.u[end]) == state_bits(serial.u[end])
                        # The same derivative with the pass folded in and as the serial loop after the
                        # route, and with a spacecraft switched off.
                        for inactive in (0, 5)
                            reference = evaluate_rhs(threaded; folded=false, inactive)
                            @test state_bits(evaluate_rhs(threaded; folded=true, inactive)) == state_bits(reference)
                            @test any(!iszero, reference.sc[1].interlink_dv)
                            inactive == 0 || @test iszero(reference.sc[inactive].interlink_dv)
                        end
                    end
                end
            end
        end
    end

    @testset "Changing the route and thread count during a solve leaves the state bit for bit" begin
        gravity_file = joinpath(pkgdir(SpaceAGORA), "data", "planets", "gravity", "EarthGGM05C.csv")
        harmonics(planet) = GravitationalHarmonicsModel(20, 20, gravity_file, planet)
        nbody(planet) = SM.NBodyGravityModel(body_names=("Sun", "Moon"), primary_body_name="Earth", planet=planet)
        srp = SM.SolarRadiationPressureModel(1.2, 12.0)
        # Orders in which a sum that regrouped the terms by kernel would round differently.
        # Third bodies and solar pressure need the SPICE kernels, which a checkout without the GRAM data lacks.
        stacks = Any[(planet -> (harmonics(planet), InverseSquaredGravityModel(gravity_gradient=true)), nothing)]
        spice = normpath(joinpath(pkgdir(SpaceAGORA), "data", "GRAMSuite.jl", "GRAM Suite 2.0", "SPICE"))
        if isdir(spice)
            push!(stacks, (planet -> (srp, harmonics(planet), nbody(planet)), spice),
                (planet -> (nbody(planet), InverseSquaredGravityModel(gravity_gradient=true), srp, harmonics(planet)), spice))
        else
            @test_skip "third bodies and solar pressure need the SPICE kernels"
        end
        no_probe = "SPACEAGORA_HARMONICS_BATCH_SPIN_BARRIER" => "off" # so that the cycle starts at once
        for (effectors, kernels) in stacks
            Threads.nthreads() >= 4 || (@test_skip "needs julia --threads>=4"; continue)
            args = hub_configuration(17; duration=3000.0, effectors)
            if kernels !== nothing
                planet = SM.Earth("", kernels)
                args = SM.SimConfig._with_configuration(args; environment_model=SM.EnvironmentModel(; planet, EI=120.0,
                    density_model=SM.NoAtmosphereModel(), ephemerides_model=SM.SpiceEphemeridesModel(),
                    thermal_model=SM.MaxwellianHeat(; thermal_accomodation_factor=1.0, planet), topography=false, wind=false))
            end
            # The file's forced serial route would leave the search nothing to switch.
            run(settings...) = SpaceAGORA.ParallelProfiles.with_forced_plan() do
                withenv(() -> run_simulation(args; return_solution=true), no_probe, settings...)
            end
            plain = run("SPACEAGORA_SOLVE_WIDTH_TRIAL" => "0")
            @test any(!iszero(sc.interlink_delta_sma) for sc in plain.u[end].sc)
            @test state_bits(run_on_route(args, :serial).u[end]) == state_bits(plain.u[end])
            for arms in ("4,2/2,3/3,1/1", "2/4", "3/4", "1/1")
                log = tempname()
                switched = run("SPACEAGORA_SOLVE_WIDTH_FORCE" => arms, "SPACEAGORA_SOLVE_WIDTH_LOG" => log)
                @test switched.t == plain.t
                @test state_bits(switched.u[end]) == state_bits(plain.u[end])
                # The cycle ran on every route the search has here, "start" and one or two more.
                routes = switched.prob.p.shared_buffers.solve_width[].routes
                @test length(routes) >= 2
                occursin(",", arms) && @test Set(last(split(row, ",")) for row in readlines(log)[2:end]) == Set(string.(routes))
            end
        end
    end

    @testset "Only declared link kinds run the interlink pass on workers" begin
        withenv("SPACEAGORA_HARMONICS_FLAT_MIN_SATS_PER_WORKER" => "1") do
            function pass_on_route(declared, rhs_mode)
                link = ProbeLink{declared}() # one link, so one record, on every edge
                args = hub_configuration(16; duration=2.0, link_for=_ -> link)
                solution = run_on_route(args, rhs_mode)
                # The run holds a copy of the link, so read the record from the run.
                run_link = solution.prob.p.args.interlink_model.graph.edge_properties[1]
                folded = solution.prob.p.shared_buffers.interlink_per_spacecraft[]
                fill!(run_link.threads_seen, false)
                du = evaluate_rhs(solution; folded)
                threads = threads_used(run_link)
                serial = evaluate_rhs(run_on_route(args, :serial); folded=false)
                return (; folded, threads, same=state_bits(du) == state_bits(serial))
            end
            for rhs_mode in (:satellite_batch, :flat_constellation_effector_queue)
                undeclared = pass_on_route(false, rhs_mode)
                @test !undeclared.folded && undeclared.threads == 1 && undeclared.same
                declared = pass_on_route(true, rhs_mode)
                @test declared.folded && declared.same
                Threads.nthreads() > 1 && @test declared.threads > 1
            end
        end
        concurrency = SM.SimulationCallbacks.concurrency
        PerSpacecraft = SM.SimulationCallbacks.PerSpacecraft
        laser = LaserMomentumLink(power_w=1.0, magnification=1.0, range_m=1e6)
        @test all(link -> concurrency(link) isa PerSpacecraft, (laser, LaserBeamLink(power_w=1.0, magnification=1.0, range_m=1e6),
            LaserBeamLink(power_w=1.0, magnification=1.0, range_m=1e6, beam=GaussianBeam(1.55e-6, 0.05, 0.1))))
        @test concurrency(LaserBeamLink(power_w=1.0, magnification=1.0, range_m=1e6, beam=OwnBeam())) isa SM.SimulationCallbacks.Serial
        model(links...) = hub_configuration(length(links) + 1; link_for=edge -> links[edge]).interlink_model
        @test SE._interlink_per_spacecraft(model(laser, laser))
        @test !SE._interlink_per_spacecraft(model(laser, ProbeLink{false}()))
        @test SE._interlink_per_spacecraft(model(laser, ProbeLink{true}()))
        @test !SE._interlink_per_spacecraft(nothing)
    end

    @testset "Results, checkpoint continuation and invalid combinations" begin
        mktempdir() do directory
            args = with_settings(gve_sma_configuration(duration=20.0);
                results=true, results_directory=directory)
            result = run_simulation(args; return_results=true, return_solution=true)
            csv = CSV.read(joinpath(directory, "simulation_results.csv"), DataFrame)
            @test names(result.table) == names(csv)
            sma_columns = ["sc$(i)_interlink_delta_sma" for i in 1:3]
            dv_columns = ["sc$(i)_interlink_dv_$(axis)" for i in 1:3 for axis in 1:3]
            @test filter(name -> occursin("interlink_delta_sma", name), names(csv)) == sma_columns
            @test filter(name -> occursin("interlink_dv", name), names(csv)) == dv_columns
            @test [last(csv[!, name]) for name in sma_columns] ≈ [sc.interlink_delta_sma for sc in result.solution.u[end].sc]
            @test [last(csv[!, name]) for name in dv_columns] ≈ vcat([collect(sc.interlink_dv) for sc in result.solution.u[end].sc]...)
            # The names before 0.6.0 stay as aliases with the same values.
            @test filter(name -> occursin("laser_delta_sma", name), names(csv)) == replace.(sma_columns, "interlink" => "laser")
            @test filter(name -> occursin("laser_dv", name), names(csv)) == replace.(dv_columns, "interlink" => "laser")
            for name in vcat(sma_columns, dv_columns)
                @test reinterpret(UInt64, result.table[!, name]) ==
                    reinterpret(UInt64, result.table[!, replace(name, "interlink" => "laser")])
            end
            # An explicit list without the alias fields writes no laser columns, and
            # only those.
            plain_fields = filter(field -> !(field.name in (:laser_dv, :laser_delta_sma)), default_save_fields(args))
            no_alias = run_simulation(with_settings(args; results=false); save_fields=plain_fields, return_results=true)
            @test names(no_alias.table) == filter(name -> !occursin("laser", name), names(result.table))
            @test !hasproperty(result.solution.u[end].sc[1], :laser_dv)
            @test !isempty(result.configuration.interlink_model.history)
            # A checkpoint keeps the interlink states under their names before 0.6.0;
            # the run's state round-trips through it with its type and bits.
            initial = SE.build_initial_conditions(args)
            stored = SE._checkpoint_state(args, initial)
            @test collect(propertynames(stored.sc[1])) == replace(collect(propertynames(initial.sc[1])),
                :interlink_dv => :laser_dv, :interlink_delta_sma => :laser_delta_sma)
            @test state_bits(stored) == state_bits(initial)
            back = SE._resumed_checkpoint_state(args, stored)
            @test typeof(back) === typeof(initial) && state_bits(back) == state_bits(initial)
            plain_args = gve_sma_configuration(duration=20.0, with_interlinks=false)
            plain_initial = SE.build_initial_conditions(plain_args)
            @test SE._checkpoint_state(plain_args, plain_initial) === plain_initial
            checkpointed = with_settings(args; results=false, checkpoint_enabled=true, checkpoint_interval_s=10.0)
            segments = run_simulation(checkpointed; return_results=true, return_solution=true)
            checkpoint_path = SM.IOConfig._checkpoint_paths(checkpointed).data
            payload = open(deserialize, checkpoint_path)
            @test (:laser_dv, :laser_delta_sma) ⊆ propertynames(payload.u.sc[1])
            @test !(:interlink_dv in propertynames(payload.u.sc[1]))
            @test state_bits(payload.u) == state_bits(segments.solution.u[end])
            times = [sample.time for sample in segments.configuration.interlink_model.history]
            @test all(diff(times) .> 0)
            @test first(times) == 0.0 && last(times) == 20.0
            resumed_args = with_settings(SM.SimConfig._with_configuration(checkpointed;
                mission_configuration=gve_sma_configuration(duration=30.0).mission_configuration);
                resume_from_checkpoint=true)
            resumed = run_simulation(resumed_args; return_results=true, return_solution=true)
            # The resumed run takes its history back from beside the checkpoint.
            resumed_history = resumed.configuration.interlink_model.history
            @test first(resumed_history).time == 0.0 && last(resumed_history).time == 30.0
            @test [sample.time for sample in resumed_history if sample.time < 20.0] == filter(<(20.0), times)
            @test resumed.solution.prob.u0.sc[1].interlink_delta_sma ≈ segments.solution.u[end].sc[1].interlink_delta_sma
            full = run_simulation(gve_sma_configuration(duration=30.0); return_solution=true)
            @test isapprox(resumed.solution.u[end], full.u[end]; atol=1e-5, rtol=1e-9)
            mismatch = SM.SimConfig._with_configuration(resumed_args; interlink_model=nothing)
            @test_throws ArgumentError run_simulation(mismatch)
            # A checkpoint whose states carry the 0.6.0 names resumes the same, bit for
            # bit; one that mixes the two pairs is refused.
            rewrite(u) = open(io -> serialize(io, merge(payload, (u=u,))), checkpoint_path, "w")
            rewrite(SE._renamed_spacecraft_state(payload.u, map(reverse, SE._INTERLINK_STATE_NAMES)))
            renamed = run_simulation(resumed_args; return_results=true, return_solution=true)
            @test hasproperty(renamed.solution.prob.u0.sc[1], :interlink_dv)
            @test state_bits(renamed.solution.u[end]) == state_bits(resumed.solution.u[end])
            rewrite(SE._renamed_spacecraft_state(payload.u, (:laser_dv => :interlink_dv,)))
            @test_throws ArgumentError run_simulation(resumed_args)
            rewrite(payload.u)
            @test_throws ArgumentError run_simulation(mismatch)
        end
        args = gve_sma_configuration(duration=20.0)
        for mode in (:split_imex, :multirate, :gravity_backbone_split)
            @test_throws ArgumentError run_simulation(SM.SimConfig._with_configuration(args;
                solver_config=SM.SolverConfig(solver_mode=mode)))
        end
        @test_throws ArgumentError run_simulation(SM.SimConfig._with_configuration(args;
            interlink_model=ConstellationInterLinkModel(constellation_link_type=:radio)))
        @test_throws ArgumentError run_constellation_ensemble(args)
        @test_throws ArgumentError run_constellation_ensemble(args; allow_gnc_effectors=true)
        @test_throws ArgumentError SE._validate_interlinks!(SM.SimConfig._with_configuration(args;
            external_propagators=(InterlinkExternalOwner(),)), :tsit5)
        invalid = deepcopy(args)
        invalid.dynamics_model.spacecraft[1].n_terminal = 0
        @test_throws ArgumentError run_simulation(invalid)
        articulated = deepcopy(args)
        sc = articulated.dynamics_model.spacecraft[1]
        panel = Link(m=1.0)
        push!(sc.links, panel)
        push!(sc.joints, Joint(sc.root, panel; joint_type=:hinge, axis=[0.0, 0.0, 1.0]))
        @test_throws ArgumentError SE._validate_interlinks!(articulated, :tsit5)
    end

    @testset "One-hour step-cap convergence" begin
        coarse = run_gve_sma_case(dt_max_orbit=10.0, save_results=false)
        fine = run_gve_sma_case(dt_max_orbit=5.0, save_results=false)
        baseline = run_simulation(gve_sma_configuration(with_interlinks=false); return_solution=true)
        for (solution, step_cap) in ((coarse, 10.0), (fine, 5.0))
            history = solution.prob.p.args.interlink_model.history
            intervals = diff([sample.time for sample in history])
            @test solution.t[end] == 3600.0
            @test all(isfinite, solution.u[end])
            @test length(history) == solution.stats.naccept + 1
            @test all(intervals .> 0)
            @test 0.9 * step_cap < maximum(intervals) <= step_cap + 1e-9
            @test !isempty(interlink_switches(history))
            @test sum(sc.interlink_delta_sma for sc in solution.u[end].sc) > 0
            for index in 1:3
                mu = solution.prob.p.args.environment_model.planet.μ
                measured = semimajor_axis(solution.u[end].sc[index], mu) - semimajor_axis(baseline.u[end].sc[index], mu)
                @test isapprox(measured, solution.u[end].sc[index].interlink_delta_sma; atol=0.01, rtol=0)
            end
        end
        @test maximum(abs(coarse.u[end].sc[i].interlink_delta_sma - fine.u[end].sc[i].interlink_delta_sma) for i in 1:3) <= 1.0
        @test maximum(norm(coarse.u[end].sc[i].interlink_dv - fine.u[end].sc[i].interlink_dv) for i in 1:3) <= 1e-3
        @test maximum(norm(coarse.u[end].sc[i].pos - fine.u[end].sc[i].pos) for i in 1:3) <= 5.0
        coarse_switches = interlink_switches(coarse.prob.p.args.interlink_model.history)
        fine_switches = interlink_switches(fine.prob.p.args.interlink_model.history)
        @test [sample.active for sample in coarse_switches] == [sample.active for sample in fine_switches]
        @test maximum(abs(a.time - b.time) for (a, b) in zip(coarse_switches, fine_switches)) <= 10.0
    end
end
end

# This file calls the RHS outside a solve, which leaves thread pools in the
# global scope (helpers/global_pools.jl).
include(joinpath(@__DIR__, "..", "..", "helpers", "global_pools.jl"))
release_global_pools!()

end # module InterlinkTests
