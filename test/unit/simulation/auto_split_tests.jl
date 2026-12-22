module AutoSplitTests
# `run_constellation_ensemble(args; split=:auto)`: the periapsis test for
# reaching the atmosphere, the partition into solves, the keyword checks, and a
# mixed constellation run as one shared solve and as grouped solves.
using Test
using LinearAlgebra
using StaticArrays
using Logging
using DataFrames
import OrdinaryDiffEq
using SpaceAGORA
using SpaceAGORA.SimulationModel
import SpaceAGORA.TelemetryVerification: make_example_config

const SM = SpaceAGORA.SimulationModel
const SC = SpaceAGORA.SimulationCampaigns
const PLANET = make_no_gram_planet(:earth)
const T0 = InitialTime(year=2020, month=1, day=1, hour=0, minute=0, second=0.0)
const MU = PLANET.μ
const BOUNDARY = PLANET.Rp_e + 120.0e3

quiet(f) = with_logger(f, ConsoleLogger(stderr, Logging.Error))

# Roots with no further parts, in a circular orbit at `altitude` meters.
function satellite(index, altitude; id=index)
    root = SM.Link(root=true, m=300.0, ref_area=2.0)
    return SM.SpacecraftModel(SM.Joint[], [root], root, true, 300.0, 0.0, root.inertia, 0, 0,
        SM.InitialCondition(a=PLANET.Rp_e + altitude, e=0.0, i=53.0, Ω=0.0, ω=0.0, ν=40.0 * index), id)
end

function configuration(spacecraft; mission_time=120.0, effectors=(SM.InverseSquaredJ2GravityModel(),), settings...)
    base = make_example_config(planet=PLANET, spacecraft=spacecraft[1], mission_time=mission_time, initial_time=T0,
        dynamic_effectors=effectors, density_model=SM.NoAtmosphereModel(), ephemerides_model=SM.SimpleEphemeridesModel(),
        orientation_sim=false, keplerian=true, EI_km=120.0, verbose=false, results=false,
        solver_config=SM.SolverConfig(solver_mode=:tsit5))
    return SM.SimConfig._with_configuration(base; dynamics_model=SM.DynamicsModel(spacecraft, effectors), settings...)
end

# A control effector that does nothing, to put one at configuration level.
struct IdleControl <: SM.AbstractControlEffectorModel end

# A model bound to a run position by its own field, which the split refuses.
struct Bound <: SpaceAGORA.AbstractForceTorqueModel
    spacecraft_index::Int
end

# A model that declares its own scope, by position in the whole run.
struct OwnScoped <: SpaceAGORA.AbstractForceTorqueModel end
SpaceAGORA.spacecraft_scope(::OwnScoped) = BoundSpacecraft((3,))

low(k) = satellite(k, 1.0e5)    # periapsis below 120 km: atmospheric
high(k) = satellite(k, 6.0e5)   # vacuum

@testset "starting in the atmosphere" begin
    starts(ic) = SC._starts_in_atmosphere(ic, MU, BOUNDARY)
    elliptic(a, e) = SM.InitialCondition(a=a, e=e, i=10.0, Ω=0.0, ω=0.0, ν=0.0)
    @test starts(elliptic(PLANET.Rp_e + 1.0e5, 0.0))
    @test !starts(elliptic(PLANET.Rp_e + 6.0e5, 0.0))
    # Apoapsis high, periapsis low.
    @test starts(elliptic(PLANET.Rp_e + 3.0e6, 0.4))
    # Hyperbolic: a < 0, periapsis a(1 - e) = 7.0e6 m is above the boundary.
    @test !starts(elliptic(-1.0e7, 1.7))
    @test starts(elliptic(-1.0e7, 1.0 + (PLANET.Rp_e + 1.0e5) / 1.0e7))
    # A semimajor axis that does not fit the eccentricity gives no periapsis.
    @test !starts(elliptic(-1.0e7, 0.5))
    @test !starts(elliptic(NaN, 0.1))

    r = PLANET.Rp_e + 1.0e5
    cart(pos, vel) = SM.CartesianInitialCondition(pos, vel)
    vc = sqrt(MU / r)
    @test starts(cart([r, 0.0, 0.0], [0.0, vc, 0.0]))
    @test !starts(cart([r + 5.0e5, 0.0, 0.0], [0.0, sqrt(MU / (r + 5.0e5)), 0.0]))
    # Elliptic with periapsis at r.
    @test starts(cart([r, 0.0, 0.0], [0.0, 1.2 * vc, 0.0]))
    # Hyperbolic and just-parabolic: the periapsis is still r.
    @test starts(cart([r, 0.0, 0.0], [0.0, 1.5 * vc, 0.0]))
    @test starts(cart([r, 0.0, 0.0], [0.0, sqrt(2) * vc, 0.0]))
    # Hyperbolic flying by high above the boundary.
    @test !starts(cart([3.0e7, 0.0, 0.0], [0.0, 8.0e3, 0.0]))
    # No angular momentum, no position, or a non-finite state: not atmospheric, no throw.
    @test !starts(cart([r, 0.0, 0.0], [-1.0e3, 0.0, 0.0]))
    @test !starts(cart([0.0, 0.0, 0.0], [0.0, 1.0e3, 0.0]))
    @test !starts(cart([NaN, 0.0, 0.0], [0.0, vc, 0.0]))
    @test !starts(cart([r, 0.0, 0.0], [0.0, Inf, 0.0]))
    # An initial condition of another type is not atmospheric.
    @test !starts(nothing)
end

# Apoapsis far above the atmosphere, periapsis below the entry interface: it
# starts in vacuum but reaches the atmosphere.
function aerobraker(index; id=index)
    root = SM.Link(root=true, m=300.0, ref_area=2.0)
    return SM.SpacecraftModel(SM.Joint[], [root], root, true, 300.0, 0.0, root.inertia, 0, 0,
        SM.InitialCondition(a=PLANET.Rp_e + 3.0e6, e=0.4, i=53.0, Ω=0.0, ω=0.0, ν=180.0), id)
end

@testset "partition into solves" begin
    groups(spacecraft; kwargs...) = SC._auto_split_groups(configuration(spacecraft; kwargs...))
    # Nobody reaches the atmosphere: one shared solve.
    g, reason = groups([high(k) for k in 1:4])
    @test g == [[1, 2, 3, 4]] && occursin("none of the 4", reason)
    # One heavy spacecraft and the rest light: two solves.
    @test groups([low(1), high(2), high(3)])[1] == [[1], [2, 3]]
    @test groups([high(1), high(2), low(3)])[1] == [[1, 2], [3]]
    # Heavy spacecraft among light ones leave a light group that is not contiguous.
    g, reason = groups([low(1), high(2), low(3), high(4)])
    @test g == [[1], [2, 4], [3]] && occursin("2 of 4", reason)
    @test groups([high(1), low(2), high(3), low(4), high(5)])[1] == [[1, 3, 5], [2], [4]]
    # Only heavy: one solve per spacecraft. Only light: one solve.
    @test groups([low(k) for k in 1:3])[1] == [[1], [2], [3]]
    @test groups([high(k) for k in 1:2])[1] == [[1, 2]]
    # A spacecraft that starts far above the atmosphere near apoapsis, with its
    # periapsis below the entry interface, is heavy.
    @test groups([aerobraker(1), high(2), high(3)])[1] == [[1], [2, 3]]
    # One spacecraft: one solve.
    g, reason = groups([low(1)])
    @test g == [[1]] && occursin("one spacecraft", reason)
    @test groups([high(1)])[1] == [[1]]
    # Any coupling keeps the whole constellation in one solve, whichever spacecraft reach the atmosphere.
    mixed = [low(1), high(2), low(3), high(4)]
    coupled(; kwargs...) = SC._auto_split_groups(SM.SimConfig._with_configuration(configuration(mixed); kwargs...))
    g, reason = coupled(interlink_model=InterlinkModel())
    @test g == [[1, 2, 3, 4]] && occursin("interlink", reason)
    g, reason = coupled(contact_models=(:contact,))
    @test g == [[1, 2, 3, 4]] && occursin("contact", reason)
    g, reason = coupled(control_model=SM.ControlModel(control_effectors=(IdleControl(),), control_rates=[1.0]))
    @test g == [[1, 2, 3, 4]] && occursin("control", reason)
    # A configuration the split refuses is not an error under :auto.
    g, reason = coupled(dynamics_model=SM.DynamicsModel(mixed, (SM.InverseSquaredJ2GravityModel(), Bound(2))))
    @test g == [[1, 2, 3, 4]] && !isempty(reason)
    # Whatever the mix, every spacecraft is in exactly one non-empty group, in increasing order.
    for pattern in ((true, false), (false, true, true), (true, false, true, false, false), (false, false), (true, true, true))
        g, _ = groups([h ? low(k) : high(k) for (k, h) in enumerate(pattern)])
        @test all(!isempty, g) && all(issorted, g)
        @test sort(reduce(vcat, g)) == 1:length(pattern)
    end
end

@testset "folder tag and run positions of a group" begin
    args = SpaceAGORA.SimulationEngine._resolve_effector_scopes(configuration([low(1), high(2), low(3), high(4)]))
    @test SC._ensemble_group_tag([2, 4]) == "group_2_n2"
    config = SC._ensemble_group_configuration(args, [2, 4])
    @test [sc.id for sc in config.dynamics_model.spacecraft] == [2, 4]
    @test config.simulation_settings.spacecraft_positions == [2, 4]
    @test [SM.SimConfig._run_position(config.simulation_settings, i) for i in 1:2] == [2, 4]
    # A group of a member that was itself split from a run keeps the positions of that run.
    offset = SM.SimConfig._with_fields(args.simulation_settings; spacecraft_position_offset=10)
    nested = SC._ensemble_group_configuration(SM.SimConfig._with_configuration(args; simulation_settings=offset), [2, 4])
    @test nested.simulation_settings.spacecraft_positions == [12, 14]
    # A single spacecraft keeps its offset and its folder.
    single = SC._ensemble_member_configuration(args, args.dynamics_model.spacecraft[3], 3, 4)
    @test single.simulation_settings.spacecraft_position_offset == 2
    @test isempty(single.simulation_settings.spacecraft_positions)
    # Results go to the group's folder.
    saving = SM.SimConfig._with_configuration(args;
        simulation_settings=SM.SimConfig._with_fields(args.simulation_settings; results=true, results_directory="out"))
    @test SC._ensemble_group_configuration(saving, [2, 4]).simulation_settings.results_directory == joinpath("out", "group_2_n2")
end

@testset "scoped dynamic effectors of a group" begin
    j2 = SM.InverseSquaredJ2GravityModel()
    effectors = (SM.InverseSquaredGravityModel(), scoped(j2, BoundSpacecraft((1, 4))), scoped(j2, BoundSpacecraft((3,))))
    spacecraft = [low(1), high(2), low(3), high(4)]
    args = SpaceAGORA.SimulationEngine._resolve_effector_scopes(configuration(spacecraft; effectors))
    # The group [2, 4]: the first J2 acts on its second spacecraft only, the second on neither.
    config = SC._ensemble_group_configuration(args, [2, 4])
    @test length(config.dynamics_model.dynamic_effectors) == 2
    table = config.dynamics_model.effector_scopes
    @test table.positions == [nothing, [2]]
    # The run's solution equals a run of those two spacecraft with the scope written for them.
    by_hand = configuration([high(2), high(4)]; effectors=(SM.InverseSquaredGravityModel(), scoped(j2, BoundSpacecraft((2,)))))
    result = quiet(() -> run_constellation_ensemble(configuration(spacecraft; effectors);
        split=:auto, merge_results=true, return_solution=true))
    expected = run_simulation(by_hand; return_solution=true)
    @test result.campaign.samples[2].value.u[end] == expected.u[end]
    # An effector that declares its own scope names positions of the whole run, which a group cannot remap.
    own = SM.SimConfig._with_configuration(args; dynamics_model=SM.DynamicsModel(args.dynamics_model.spacecraft, (OwnScoped(),)))
    @test_throws ArgumentError SC._ensemble_group_effectors(own, [2, 4])
    # Under :auto a group it cannot build is not an error: the run keeps one shared solve.
    # OwnScoped names position 3, which here is in the light group [2, 3].
    mixed = [low(1), high(2), high(3), low(4)]
    kept = quiet(() -> run_constellation_ensemble(
        SM.SimConfig._with_configuration(configuration(mixed);
            dynamics_model=SM.DynamicsModel(mixed, (SM.InverseSquaredGravityModel(), OwnScoped())));
        split=:auto, merge_results=true))
    @test length(kept.campaign.samples) == 1 && startswith(kept.split_reason, "its spacecraft cannot be grouped")
    # Under :always the solve of the spacecraft it names (position 3) fails: that solve has one spacecraft.
    each = quiet(() -> run_constellation_ensemble(
        SM.SimConfig._with_configuration(configuration(mixed);
            dynamics_model=SM.DynamicsModel(mixed, (SM.InverseSquaredGravityModel(), OwnScoped())));
        split=:always, merge_results=true))
    @test each.constellation.success == [true, true, false, true]
    @test each.campaign.samples[3].error isa ArgumentError
end

@testset "an automatic split stays in this process" begin
    # The caller prepared no workers for a split it did not ask for.
    @test SC._auto_split_route_tuning(nothing).process_max_workers == 1
    tuning = SC._campaign_route_tuning()
    @test SC._auto_split_route_tuning(tuning) === tuning
end

@testset "split keyword" begin
    args = configuration([low(1), low(2)])
    @test_throws ArgumentError run_constellation_ensemble(args; split=:sometimes, merge_results=true)
    @test_throws ArgumentError run_constellation_ensemble(args; split=:auto)
    @test_throws ArgumentError run_constellation_ensemble(args; split=:never)
    # The removed keyword is refused, not passed on silently to run_simulation.
    @test_throws ArgumentError run_constellation_ensemble(args; merge_results=true, min_atmospheric=4)
    # :never keeps one shared solve whatever the atmospheric count.
    forced = quiet(() -> run_constellation_ensemble(args; split=:never, merge_results=true))
    @test forced isa ConstellationEnsembleResult && length(forced.campaign.samples) == 1
    @test sort(unique(forced.members.spacecraft)) == [1, 2]
    @test forced.split_reason == "split=:never" && forced.constellation.solve == [1, 1]
    # The default is :auto with merge_results=true (both spacecraft reach the
    # atmosphere: one solve each) and the split without it; :always splits a merged run.
    auto = quiet(() -> run_constellation_ensemble(args; merge_results=true))
    @test length(auto.campaign.samples) == 2 && auto.constellation.solve == [1, 2] && !isempty(auto.split_reason)
    always = quiet(() -> run_constellation_ensemble(args; merge_results=true, split=:always))
    @test length(always.campaign.samples) == 2 && always.constellation.solve == [1, 2]
    @test occursin("split=:always", always.split_reason)
    @test length(quiet(() -> run_constellation_ensemble(args)).samples) == 2
end

@testset "mixed constellation, grouped solves" begin
    spacecraft = [low(1), high(2), low(3), high(4)]
    args = configuration(spacecraft)
    logs = Test.TestLogger()
    grouped = with_logger(logs) do
        run_constellation_ensemble(args; split=:auto, merge_results=true, return_solution=true)
    end
    whole = quiet(() -> run_constellation_ensemble(args; split=:never, merge_results=true))
    always = quiet(() -> run_constellation_ensemble(args; split=:always, merge_results=true))
    messages = [l.message for l in logs.logs if l.level == Logging.Info && occursin("split=:auto", l.message)]
    @test length(messages) == 1 && occursin("3 solves", messages[1]) && occursin("[[1], [2, 4], [3]]", messages[1])

    # The light group's solve is the solve of exactly its spacecraft: it takes no step of a heavy one.
    @test length(grouped.campaign.samples) == 3
    alone = run_simulation(configuration([high(2), high(4)]); return_solution=true)
    light = grouped.campaign.samples[2].value
    @test light.t == alone.t && light.u[end] == alone.u[end]
    # A heavy spacecraft's solve is its solve under :always.
    solo = quiet(() -> run_constellation_ensemble(args; split=:always, merge_results=true, return_solution=true))
    for (solve, position) in ((1, 1), (3, 3))
        heavy = grouped.campaign.samples[solve].value
        @test heavy.t == solo.campaign.samples[position].value.t && heavy.u[end] == solo.campaign.samples[position].value.u[end]
    end

    # One identity per spacecraft, whatever the grouping.
    @test grouped.constellation.spacecraft == [1, 2, 3, 4]
    @test grouped.constellation.spacecraft_id == [1, 2, 3, 4]
    @test grouped.constellation.solve == [1, 2, 3, 2]
    @test grouped.constellation.success == fill(true, 4)
    @test grouped.constellation.member_tag == always.constellation.member_tag
    @test grouped.constellation.results_subdirectory == fill(".", 4)
    @test whole.constellation.solve == fill(1, 4) && always.constellation.solve == 1:4
    @test occursin("2 of 4", grouped.split_reason)
    @test names(grouped.members) == names(whole.members) == names(always.members)
    @test names(grouped.constellation) == names(whole.constellation) == names(always.constellation)
    @test sort(unique(grouped.members.spacecraft)) == [1, 2, 3, 4]
    @test count(==(2), grouped.members.spacecraft) == count(==(1), grouped.members.spacecraft)

    # Each spacecraft's last row. A shared solve takes common steps and a group its own,
    # so the end states differ by integration error; a wrong spacecraft mapping would
    # differ by the spacecraft's separation (tens of kilometers). 1 mm is far below it.
    function final(result, k)
        rows = result.members[result.members.spacecraft .== k, :]
        return SVector(rows.pos_1[end], rows.pos_2[end], rows.pos_3[end])
    end
    tolerance = 1.0e-3
    worst = maximum(norm(final(whole, k) - final(grouped, k)) for k in 1:4)
    @info "auto split grouped case: largest end-position difference $(worst) m"
    @test worst < tolerance
    @test maximum(norm(final(always, k) - final(grouped, k)) for k in 1:4) < tolerance
    apart = minimum(norm(final(whole, j) - final(whole, k)) for j in 1:4 for k in (j + 1):4)
    @test apart > 1000 * tolerance
end

@testset "plane and slot of a grouped spacecraft" begin
    slotted(sc, plane, slot) = SM.SimConfig._with_fields(sc; constellation_slot=ConstellationSlot(plane, slot))
    spacecraft = [low(1), high(2), slotted(high(3), 2, 5)]
    result = quiet(() -> run_constellation_ensemble(configuration(spacecraft); merge_results=true))
    @test result.constellation.solve == [1, 2, 2]
    @test isequal(result.constellation.plane, [missing, missing, 2])
    @test isequal(result.constellation.slot, [missing, missing, 5])
    rows = result.members[result.members.spacecraft .== 3, :]
    @test all(==(5), rows.slot) && all(==(3), rows.spacecraft_id)
end

@testset "a group writes its own folder" begin
    mktempdir() do dir
        base = configuration([low(1), high(2), high(3)])
        args = SM.SimConfig._with_configuration(base; simulation_settings=SM.SimConfig._with_fields(base.simulation_settings;
            results=true, results_directory=dir, generate_plots=false, save_csv=false))
        result = quiet(() -> run_constellation_ensemble(args; merge_results=true))
        @test isdir(joinpath(dir, "sat_1_id_1")) && isdir(joinpath(dir, "group_2_n2"))
        @test !isdir(joinpath(dir, "sat_2_id_2"))
        @test result.constellation.member_tag == ["sat_1_id_1", "sat_2_id_2", "sat_3_id_3"]
        @test result.constellation.results_subdirectory == [".", joinpath("..", "group_2_n2"), joinpath("..", "group_2_n2")]
        @test sort(unique(result.members.spacecraft)) == [1, 2, 3]
    end
end

@testset "a failed group fails every spacecraft in it" begin
    # A light spacecraft with a non-finite state: its group's solve fails.
    broken = SM.SimConfig._with_fields(high(3);
        initial_condition=SM.CartesianInitialCondition([NaN, 0.0, 0.0], [0.0, 7.5e3, 0.0]))
    args = configuration([low(1), high(2), broken])
    result = quiet(() -> run_constellation_ensemble(args; merge_results=true))
    @test result.constellation.solve == [1, 2, 2]
    @test result.constellation.success == [true, false, false]
    @test !ismissing(result.constellation.error[2]) && result.constellation.error[2] == result.constellation.error[3]
    @test [s.success for s in result.campaign.samples] == [true, false]
    @test sort(unique(result.members.spacecraft)) == [1]
    @test_throws Exception quiet(() -> run_constellation_ensemble(args; merge_results=true, fail_fast=true))
end

end # module AutoSplitTests
