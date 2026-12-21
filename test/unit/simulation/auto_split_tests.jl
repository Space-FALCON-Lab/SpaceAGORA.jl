module AutoSplitTests
# `run_constellation_ensemble(args; split=:auto)`: the periapsis test for starting
# in the atmosphere, the split decision, the keyword checks, and a mixed
# constellation run as one shared solve and as a split.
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

function configuration(spacecraft; mission_time=120.0, settings...)
    effectors = (SM.InverseSquaredJ2GravityModel(),)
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

@testset "split decision" begin
    decide(args, n=4) = SC._auto_split_decision(args, n)
    four = [low(k) for k in 1:4]
    split, reason = decide(configuration(four))
    @test split && occursin("4 of 4", reason)
    # The threshold is respected.
    @test decide(configuration([low(1), low(2), low(3), high(4)]), 4)[1] == false
    @test decide(configuration([low(1), low(2), low(3), high(4)]), 3)[1]
    @test occursin("fewer than min_atmospheric=4", decide(configuration([low(1), high(2), high(3)]))[2])
    # All vacuum, and one spacecraft.
    @test !decide(configuration([high(k) for k in 1:4]))[1]
    split, reason = decide(configuration([low(1)]), 1)
    @test !split && occursin("one spacecraft", reason)
    # Coupled setups stay whole whatever the count.
    coupled(; kwargs...) = SM.SimConfig._with_configuration(configuration(four); kwargs...)
    split, reason = decide(coupled(interlink_model=InterlinkModel()))
    @test !split && occursin("interlink", reason)
    split, reason = decide(coupled(contact_models=(:contact,)))
    @test !split && occursin("contact", reason)
    split, reason = decide(coupled(control_model=SM.ControlModel(control_effectors=(IdleControl(),), control_rates=[1.0])))
    @test !split && occursin("control", reason)
    # A configuration the split refuses is not an error under :auto.
    split, reason = decide(coupled(dynamics_model=SM.DynamicsModel(four,
        (SM.InverseSquaredJ2GravityModel(), Bound(2)))))
    @test !split && !isempty(reason)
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
    # :never keeps one shared solve whatever the atmospheric count.
    forced = quiet(() -> run_constellation_ensemble(args; split=:never, merge_results=true))
    @test forced isa ConstellationEnsembleResult && length(forced.campaign.samples) == 1
    @test sort(unique(forced.members.spacecraft)) == [1, 2]
    # The default is :auto with merge_results=true (2 of 2 atmospheric, below the
    # threshold: one solve) and the split without it; :always splits a merged run.
    @test length(quiet(() -> run_constellation_ensemble(args; merge_results=true)).campaign.samples) == 1
    @test length(quiet(() -> run_constellation_ensemble(args; merge_results=true, split=:always)).campaign.samples) == 2
    @test length(quiet(() -> run_constellation_ensemble(args)).samples) == 2
end

@testset "mixed constellation, one solve and split" begin
    args = configuration([low(1), low(2), high(3)])
    @test SC._auto_split_decision(args, 2)[1]
    @test !SC._auto_split_decision(args, 3)[1]
    # min_atmospheric=3 keeps one solve; min_atmospheric=2 splits. Both log the decision.
    logs = Test.TestLogger()
    whole = with_logger(logs) do
        run_constellation_ensemble(args; split=:auto, min_atmospheric=3, merge_results=true, return_results=true)
    end
    separate = with_logger(logs) do
        run_constellation_ensemble(args; split=:auto, min_atmospheric=2, merge_results=true, return_results=true)
    end
    messages = [l.message for l in logs.logs if l.level == Logging.Info && occursin("split=:auto", l.message)]
    @test length(messages) == 2
    @test occursin("one shared solve", messages[1]) && occursin("one solve per spacecraft", messages[2])
    @test occursin("2 spacecraft start in the atmosphere, min_atmospheric=3", messages[1])

    @test whole isa ConstellationEnsembleResult && separate isa ConstellationEnsembleResult
    @test length(whole.campaign.samples) == 1 && length(separate.campaign.samples) == 3
    @test names(whole.members) == names(separate.members)
    @test names(whole.constellation) == names(separate.constellation)
    @test whole.constellation.spacecraft == separate.constellation.spacecraft == [1, 2, 3]
    @test whole.constellation.spacecraft_id == separate.constellation.spacecraft_id
    @test whole.constellation.success == separate.constellation.success == [true, true, true]
    for table in (whole.members, separate.members)
        @test sort(unique(table.spacecraft)) == [1, 2, 3]
    end

    # Each spacecraft's last row. The shared solve takes one step for all three,
    # the split one per spacecraft, so the end states differ by integration error;
    # Both runs share one tolerance, so a wrong spacecraft mapping (the spacecraft
    # are tens of kilometers apart) fails while integration differences pass.
    # Observed 9.2e-8 m (Windows, Julia 1.12.7); 1 mm leaves room for other
    # platforms and solver versions and is still far below the separation.
    function final(result, k)
        rows = result.members[result.members.spacecraft .== k, :]
        return SVector(rows.pos_1[end], rows.pos_2[end], rows.pos_3[end])
    end
    tolerance = 1.0e-3
    worst = maximum(norm(final(whole, k) - final(separate, k)) for k in 1:3)
    @info "auto split mixed case: largest end-position difference $(worst) m"
    @test worst < tolerance
    apart = minimum(norm(final(whole, j) - final(whole, k)) for j in 1:3 for k in (j + 1):3)
    @test apart > 1000 * tolerance
end

end # module AutoSplitTests
