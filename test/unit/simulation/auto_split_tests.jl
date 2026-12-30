module AutoSplitTests
# `run_constellation_ensemble(args; split=:auto)`: the partition into solves, the
# keyword checks, and a mixed constellation run as one shared solve and as
# solves of one spacecraft each.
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
SpaceAGORA.wrench(::OwnScoped, x::SpaceAGORA.StateSample, env::SpaceAGORA.EnvironmentSample, t::Float64) =
    (SVector(0.0, 0.0, 0.0), SVector(0.0, 0.0, 0.0))

low(k) = satellite(k, 1.0e5)    # periapsis below 120 km: atmospheric
high(k) = satellite(k, 6.0e5)   # vacuum

@testset "partition into solves" begin
    groups(spacecraft; kwargs...) = SC._auto_split_groups(configuration(spacecraft; kwargs...))
    # Every spacecraft runs alone, vacuum or atmospheric.
    g, reason = groups([high(k) for k in 1:4])
    @test g == [[1], [2], [3], [4]] && occursin("4 spacecraft", reason)
    @test groups([low(1), high(2), low(3), high(4)])[1] == [[1], [2], [3], [4]]
    # One spacecraft: one solve.
    g, reason = groups([low(1)])
    @test g == [[1]] && occursin("one spacecraft", reason)
    # Any coupling keeps the whole constellation in one solve.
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
end

@testset "scoped dynamic effectors of one spacecraft" begin
    j2 = SM.InverseSquaredJ2GravityModel()
    effectors = (SM.InverseSquaredGravityModel(), scoped(j2, BoundSpacecraft((1, 4))), scoped(j2, BoundSpacecraft((3,))))
    spacecraft = [low(1), high(2), low(3), high(4)]
    args = SpaceAGORA.SimulationEngine._resolve_effector_scopes(configuration(spacecraft; effectors))
    # Spacecraft 4 keeps the first J2 only, scoped to its position in its own solve.
    single = SC._ensemble_member_configuration(args, args.dynamics_model.spacecraft[3], 3, 4)
    @test single.simulation_settings.spacecraft_position_offset == 2
    @test isempty(single.simulation_settings.spacecraft_positions)
    result = quiet(() -> run_constellation_ensemble(configuration(spacecraft; effectors); merge_results=true, return_solution=true))
    expected = run_simulation(configuration([high(4)]; effectors=(SM.InverseSquaredGravityModel(), j2)); return_solution=true)
    @test result.campaign.samples[4].value.u[end] == expected.u[end]
    # An effector that declares its own scope names positions of the whole run, which a solve of
    # one spacecraft lacks: :auto keeps one shared solve and succeeds, :always fails the member it names.
    mixed = [high(1), high(2), high(3), high(4)]
    own = SM.SimConfig._with_configuration(configuration(mixed);
        dynamics_model=SM.DynamicsModel(mixed, (SM.InverseSquaredGravityModel(), OwnScoped())))
    auto = quiet(() -> run_constellation_ensemble(own; merge_results=true))
    @test length(auto.campaign.samples) == 1 && auto.constellation.solve == [1, 1, 1, 1]
    @test occursin("spacecraft_scope", auto.split_reason) && all(auto.constellation.success)
    always = quiet(() -> run_constellation_ensemble(own; split=:always, merge_results=true))
    @test always.constellation.success == [true, true, false, true]
    @test always.campaign.samples[3].error isa ArgumentError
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
    # The default is :auto with merge_results=true (one solve each) and the split without it; :always splits a merged run.
    auto = quiet(() -> run_constellation_ensemble(args; merge_results=true))
    @test length(auto.campaign.samples) == 2 && auto.constellation.solve == [1, 2] && !isempty(auto.split_reason)
    always = quiet(() -> run_constellation_ensemble(args; merge_results=true, split=:always))
    @test length(always.campaign.samples) == 2 && always.constellation.solve == [1, 2]
    @test occursin("split=:always", always.split_reason)
    @test length(quiet(() -> run_constellation_ensemble(args)).samples) == 2
end

@testset "mixed constellation, one solve per spacecraft" begin
    spacecraft = [low(1), high(2), low(3), high(4)]
    args = configuration(spacecraft)
    logs = Test.TestLogger()
    auto = with_logger(logs) do
        run_constellation_ensemble(args; split=:auto, merge_results=true)
    end
    whole = quiet(() -> run_constellation_ensemble(args; split=:never, merge_results=true))
    always = quiet(() -> run_constellation_ensemble(args; split=:always, merge_results=true))
    messages = [l.message for l in logs.logs if l.level == Logging.Info && occursin("split=:auto", l.message)]
    @test length(messages) == 1 && occursin("4 solves", messages[1]) && occursin("[[1], [2], [3], [4]]", messages[1])

    # :auto is the split of :always, one identity per spacecraft.
    @test length(auto.campaign.samples) == 4 && all(s -> s.success, auto.campaign.samples)
    @test auto.constellation.spacecraft == [1, 2, 3, 4]
    @test auto.constellation.spacecraft_id == [1, 2, 3, 4]
    @test auto.constellation.solve == [1, 2, 3, 4] == always.constellation.solve
    @test auto.constellation.success == fill(true, 4)
    @test auto.constellation.member_tag == always.constellation.member_tag
    @test whole.constellation.solve == fill(1, 4)
    @test occursin("each of the 4", auto.split_reason)
    @test names(auto.members) == names(whole.members) == names(always.members)
    @test names(auto.constellation) == names(whole.constellation) == names(always.constellation)
    @test sort(unique(auto.members.spacecraft)) == [1, 2, 3, 4]

    # A shared solve takes common steps and a solve of one its own, so end states differ by
    # integration error; a wrong spacecraft mapping would differ by the separation (tens of
    # kilometers). 1 mm is far below it.
    function final(result, k)
        rows = result.members[result.members.spacecraft .== k, :]
        return SVector(rows.pos_1[end], rows.pos_2[end], rows.pos_3[end])
    end
    tolerance = 1.0e-3
    worst = maximum(norm(final(whole, k) - final(auto, k)) for k in 1:4)
    @info "auto split case: largest end-position difference $(worst) m"
    @test worst < tolerance
    @test maximum(norm(final(always, k) - final(auto, k)) for k in 1:4) < tolerance
    apart = minimum(norm(final(whole, j) - final(whole, k)) for j in 1:4 for k in (j + 1):4)
    @test apart > 1000 * tolerance
end

@testset "members run at once on threads under :auto" begin
    # The router is not asked: the members run on min(members, threads) threads, one inner thread each.
    result = quiet(() -> run_constellation_ensemble(configuration([high(k) for k in 1:3]); merge_results=true))
    @test result.campaign.route === (Threads.nthreads() > 1 ? :threads : result.campaign.route)
    @test result.campaign.threads == min(3, Threads.nthreads()) || Threads.nthreads() == 1
end

@testset "plane and slot of a spacecraft" begin
    slotted(sc, plane, slot) = SM.SimConfig._with_fields(sc; constellation_slot=ConstellationSlot(plane, slot))
    spacecraft = [low(1), high(2), slotted(high(3), 2, 5)]
    result = quiet(() -> run_constellation_ensemble(configuration(spacecraft); merge_results=true))
    @test result.constellation.solve == [1, 2, 3]
    @test isequal(result.constellation.plane, [missing, missing, 2])
    @test isequal(result.constellation.slot, [missing, missing, 5])
    rows = result.members[result.members.spacecraft .== 3, :]
    @test all(==(5), rows.slot) && all(==(3), rows.spacecraft_id)
end

@testset "a failed solve fails its spacecraft only" begin
    broken = SM.SimConfig._with_fields(high(3);
        initial_condition=SM.CartesianInitialCondition([NaN, 0.0, 0.0], [0.0, 7.5e3, 0.0]))
    args = configuration([low(1), high(2), broken])
    result = @test_logs (:warn, r"1 of 3 spacecraft solves failed.*First: spacecraft 3: ") match_mode=:any run_constellation_ensemble(args; merge_results=true)
    @test result.constellation.solve == [1, 2, 3]
    @test result.constellation.success == [true, true, false]
    @test [s.success for s in result.campaign.samples] == [true, true, false]
    @test sort(unique(result.members.spacecraft)) == [1, 2]
    @test_throws Exception quiet(() -> run_constellation_ensemble(args; merge_results=true, fail_fast=true))
end

# Idle default-pool threads are parked while single-thread solves run. `_LAST_PARK`
# records the parked-thread count of the latest parked campaign and whether all its tasks ended.
@testset "parked campaigns" begin
    nt = Threads.nthreads()
    nt >= 3 || return
    defaults = Threads.threadpooltids(:default)
    reset() = (SC._LAST_PARK[] = (threads=-1, all_done=false))
    # From the interactive thread when there is one, as a REPL would: the caller's own thread is then not lost to the solves.
    oncaller(f) = Threads.threadpoolsize(:interactive) > 0 ? fetch(Threads.@spawn :interactive f()) : f()
    run(spacecraft; kw...) = oncaller(() -> quiet(() -> run_constellation_ensemble(configuration(spacecraft); merge_results=true, kw...)))
    free() = oncaller(() -> length(SC._park_worker_tids()))
    function finals(result)
        rows = result.members
        return [(rows.pos_1[findlast(==(k), rows.spacecraft)], rows.pos_2[findlast(==(k), rows.spacecraft)]) for k in sort(unique(rows.spacecraft))]
    end
    # Every parked task has ended and every default thread runs work again.
    function released()
        SC._LAST_PARK[].all_done || return false
        tasks = [begin t = Task(() -> Threads.threadid()); t.sticky = true
                 ccall(:jl_set_task_tid, Cint, (Any, Cint), t, tid - 1); schedule(t); t end for tid in defaults]
        return timedwait(() -> all(istaskdone, tasks), 20.0) === :ok
    end

    @testset "same states as the unparked path, and every default thread used" begin
        spacecraft = [high(k) for k in 1:nt]
        reset()
        parked = run(spacecraft)
        @test parked.campaign.threads == free()
        Threads.threadpoolsize(:interactive) > 0 && @test free() == length(defaults)
        @test SC._LAST_PARK[].threads == 0
        @test released()
        reset()
        unparked = withenv(() -> run(spacecraft), "SPACEAGORA_INNER_THREAD_BUDGET" => "1")
        @test SC._LAST_PARK[].threads == -1
        @test finals(parked) == finals(unparked)
    end

    @testset "threads beyond the width park" begin
        reset()
        run([high(k) for k in 1:2])
        @test SC._LAST_PARK[].threads == free() - 2
        @test released()
    end

    @testset "a member of several spacecraft leaves the threads unparked" begin
        members = [configuration([high(1), high(2)]), configuration([high(3)]), configuration([high(4)])]
        reset()
        result = oncaller(() -> quiet(() -> SC._run_constellation_members(members[1], members, false, nothing, (;), true; all_at_once=true)))
        @test length(result.samples) == 3
        @test SC._LAST_PARK[].threads == -1
    end

    @testset "a forced threads@w2+b1 plan parks the rest" begin
        reset()
        result = SpaceAGORA.ParallelProfiles.with_forced_plan(() -> run([high(k) for k in 1:4]); campaign="threads@w2+b1")
        @test result.campaign.threads == 2
        @test SC._LAST_PARK[].threads == free() - 2
        @test released()
        reset()
        SpaceAGORA.ParallelProfiles.with_forced_plan(() -> run([high(k) for k in 1:4]); campaign="threads@w2+b2")
        @test SC._LAST_PARK[].threads == -1
    end

    @testset "a collection inside a solve completes while others park" begin
        reset()
        res = SC._run_parked_threads(i -> (GC.gc(); i), 4, 2, false)
        @test [s.value for s in res.samples] == 1:4
        @test released()
    end

    @testset "an error releases every parked thread" begin
        for fail_fast in (false, true)
            reset()
            f = i -> i == 2 ? error("member failed") : i
            if fail_fast
                @test_throws ErrorException SC._run_parked_threads(f, 4, 2, true)
            else
                res = SC._run_parked_threads(f, 4, 2, false)
                @test [s.success for s in res.samples] == [true, false, true, true]
            end
            @test released()
        end
    end

    @testset "tasks, timers and async work in a solve do not hang" begin
        reset()
        f = function (i)
            a = fetch(Threads.@spawn i + 1)
            b = fetch(@async i + 2)
            t = Timer(0.05); wait(t)
            return a + b
        end
        res = Ref{Any}()
        job = Threads.@spawn (res[] = SC._run_parked_threads(f, 4, 2, false))
        @test timedwait(() -> istaskdone(job), 60.0) === :ok
        @test [s.value for s in res[].samples] == [2i + 3 for i in 1:4]
        @test released()
    end

    @testset "a finished campaign keeps nothing of its solves alive" begin
        reset()
        function run_and_forget()
            big = zeros(10^6)
            job = Threads.@spawn SC._run_parked_threads(i -> length(big), 4, 2, false)
            @test timedwait(() -> istaskdone(job), 60.0) === :ok
            return WeakRef(big)
        end
        ref = run_and_forget()
        # A thread holds the last task it ran until it runs another; released() runs one on each.
        @test released()
        GC.gc(); GC.gc()
        @test ref.value === nothing
    end

    @testset "a finished constellation run keeps nothing of its campaign alive" begin
        reset()
        function run_and_forget()
            spacecraft = [high(k) for k in 1:3]
            config = configuration(spacecraft)
            oncaller(() -> quiet(() -> run_constellation_ensemble(config; merge_results=true)))
            return WeakRef(config.dynamics_model.spacecraft)
        end
        ref = run_and_forget()
        @test released()
        fetch(Threads.@spawn :interactive nothing)   # the interactive thread's last task, as above
        GC.gc(); GC.gc()
        @test ref.value === nothing
    end

    @testset "two campaigns at once do not deadlock, and the claim is released" begin
        spacecraft = [high(k) for k in 1:nt]
        reset()
        reference = finals(run(spacecraft))
        # While one campaign is parked, another runs unparked, with the same states.
        SC._PARKED_CAMPAIGN[] = true
        reset()
        try
            @test finals(run(spacecraft)) == reference
            @test SC._LAST_PARK[].threads == -1
        finally
            SC._PARKED_CAMPAIGN[] = false
        end
        # Two campaigns started from two tasks at once.
        jobs = [Threads.@spawn(quiet(() -> run_constellation_ensemble(configuration(spacecraft); merge_results=true))) for _ in 1:2]
        @test timedwait(() -> all(istaskdone, jobs), 120.0) === :ok
        @test all(istaskdone, jobs) && all(j -> !istaskfailed(j) && finals(fetch(j)) == reference, jobs)
        @test !SC._PARKED_CAMPAIGN[]
        @test released()
        # An error leaves no claim behind: the next campaign parks.
        broken = SM.SimConfig._with_fields(high(2);
            initial_condition=SM.CartesianInitialCondition([NaN, 0.0, 0.0], [0.0, 7.5e3, 0.0]))
        @test_throws Exception run([high(1), broken, high(3)]; fail_fast=true)
        @test !SC._PARKED_CAMPAIGN[]
        reset()
        run(spacecraft)
        @test SC._LAST_PARK[].threads >= 0
        @test released()
    end

    @testset "no parking in a nested campaign or with a budget set by hand" begin
        reset()
        SpaceAGORA.ParallelProfiles.with_outer_split(() -> run([high(k) for k in 1:3]), 1)
        @test SC._LAST_PARK[].threads == -1
        reset()
        withenv(() -> run([high(k) for k in 1:3]), "SPACEAGORA_INNER_THREAD_BUDGET" => "2")
        @test SC._LAST_PARK[].threads == -1
    end
end

end # module AutoSplitTests
