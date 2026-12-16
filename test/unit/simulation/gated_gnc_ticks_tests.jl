module GatedGNCTicksTests
# Periodic guidance and control clocks gated on the atmosphere (`guidance_gates`,
# `control_gates`): configuration checks, and a run on an orbit that dips below the
# entry interface, where a gated clock ticks only on the grid and only inside.
using Test, LinearAlgebra, StaticArrays, SpaceAGORA
import SpaceAGORA.TelemetryVerification: make_example_config
const SM = SpaceAGORA.SimulationModel

# Records each tick's time and the altitude (m) of the spacecraft.
mutable struct AltitudeRecorder <: AbstractControlEffectorModel
    radius_m::Float64
    ticks::Vector{Float64}
    altitude_m::Vector{Float64}
end
AltitudeRecorder(planet) = AltitudeRecorder(planet.Rp_e, Float64[], Float64[])
function SpaceAGORA.update_control!(r::AltitudeRecorder, u, p, t::Float64, i::Int64)
    push!(r.ticks, t)
    push!(r.altitude_m, norm(u.sc[i].pos) - r.radius_m)
    return nothing
end
SpaceAGORA.control_wrench(::AltitudeRecorder, x, p, t) = (SVector(0.0, 0.0, 0.0), SVector(0.0, 0.0, 0.0))

# Records each tick's time and the altitude (m) of each spacecraft it is called for.
mutable struct PerSpacecraftRecorder <: AbstractControlEffectorModel
    radius_m::Float64
    ticks::Vector{Vector{Float64}}
    altitude_m::Vector{Vector{Float64}}
end
PerSpacecraftRecorder(planet, n) = PerSpacecraftRecorder(planet.Rp_e, [Float64[] for _ in 1:n], [Float64[] for _ in 1:n])
function SpaceAGORA.update_control!(r::PerSpacecraftRecorder, u, p, t::Float64, i::Int64)
    push!(r.ticks[i], t)
    push!(r.altitude_m[i], norm(u.sc[i].pos) - r.radius_m)
    return nothing
end
SpaceAGORA.control_wrench(::PerSpacecraftRecorder, x, p, t) = (SVector(0.0, 0.0, 0.0), SVector(0.0, 0.0, 0.0))

struct GuidanceRecorder
    ticks::Vector{Float64}
end
SpaceAGORA.update_guidance!(r::GuidanceRecorder, u, p, t::Float64, i::Int) = (push!(r.ticks, t); nothing)

struct EventDriven <: AbstractControlEffectorModel end
SpaceAGORA.tick_schedule(::EventDriven) = :event_driven

const PERIOD_S = 60.0
const MISSION_S = 4500.0
const EI_M = 300e3

# From apoapsis at 1000 km to a 100 km perigee: below the 300 km entry interface
# from about 2300 s to 3500 s.
function dipping_config(; control, guidance, settings=nothing)
    planet = SM.Earth()
    ra, rp = planet.Rp_e + 1000e3, planet.Rp_e + 100e3
    v = sqrt(planet.μ * (2 / ra - 2 / (ra + rp)))
    root = SM.Link(root=true, m=100.0, dims=MVector(1.0, 1.0, 1.0))
    ic = SM.CartesianInitialCondition(SVector(ra, 0.0, 0.0), SVector(0.0, v, 0.0); q=SVector(0.0, 0.0, 0.0, 1.0))
    sc = SM.SpacecraftModel(links=[root], root=root, prop_mass=1.0, inertia_tensor=root.inertia, initial_condition=ic, id=1)
    args = make_example_config(planet=planet, spacecraft=sc, mission_time=MISSION_S,
        initial_time=SM.InitialTime(year=2020, month=1, day=1, hour=0, minute=0, second=0.0),
        dynamic_effectors=(SM.InverseSquaredGravityModel(),), ephemerides_model=SM.SimpleEphemeridesModel(),
        orientation_sim=true, keplerian=false, EI_km=EI_M / 1e3, verbose=false, results=false)
    return SM.SimConfig._with_configuration(args; control_model=control, guidance_model=guidance,
        simulation_settings=settings === nothing ? args.simulation_settings : settings(args.simulation_settings))
end

# `dipping_config` with a second spacecraft on the same orbit, 1.325 rad of true
# anomaly before periapsis, so its pass (about 300 s to 1900 s) ends before the
# first one's starts (2040 s).
function two_spacecraft_config(; control, settings=nothing)
    args = dipping_config(; control, guidance=SM.GuidanceModel(), settings)
    planet = SM.Earth()
    ra, rp = planet.Rp_e + 1000e3, planet.Rp_e + 100e3
    a, e = (ra + rp) / 2, (ra - rp) / (ra + rp)
    semilatus = a * (1 - e^2)
    speed = sqrt(planet.μ / semilatus)
    root = SM.Link(root=true, m=100.0, dims=MVector(1.0, 1.0, 1.0))
    ν = 2π - 1.325
    r = semilatus / (1 + e * cos(ν))
    # The first spacecraft's frame: apoapsis on +x, so the perifocal frame is rotated by pi.
    ic = SM.CartesianInitialCondition(-r * SVector(cos(ν), sin(ν), 0.0), -speed * SVector(-sin(ν), e + cos(ν), 0.0);
        q=SVector(0.0, 0.0, 0.0, 1.0))
    second = SM.SpacecraftModel(links=[root], root=root, prop_mass=1.0, inertia_tensor=root.inertia, initial_condition=ic, id=2)
    spacecraft = SM.SpacecraftModel[args.dynamics_model.spacecraft[1], second]
    return SM.SimConfig._with_configuration(args; dynamics_model=SM.DynamicsModel(spacecraft, (SM.InverseSquaredGravityModel(),)))
end

@testset "gated GNC ticks" begin
    @testset "configuration" begin
        r = GuidanceRecorder(Float64[])
        @test SM.ControlModel(control_effectors=(AltitudeRecorder(SM.Earth()),), control_rates=[1.0]).control_gates == [:always]
        @test SM.GuidanceModel(guidance_effectors=(r,), guidance_rates=[1.0]).guidance_gates == [:always]
        @test SM.ControlModel(()  , Float64[]).control_gates == Symbol[]
        gated = SM.GuidanceModel(guidance_effectors=(r,), guidance_rates=[1.0], guidance_gates=[:in_atmosphere])
        @test gated.guidance_gates == [:in_atmosphere]
        for (build, effector) in ((SM.ControlModel, :control), (SM.GuidanceModel, :guidance))
            model = effector === :control ? AltitudeRecorder(SM.Earth()) : r
            kw(gates) = (; Symbol(effector, :_effectors) => (model,), Symbol(effector, :_rates) => [1.0],
                Symbol(effector, :_gates) => gates)
            @test_throws ArgumentError build(; kw([:always, :always])...)
            @test_throws ArgumentError build(; kw(Symbol[])...)
            @test_throws ArgumentError build(; kw([:sometimes])...)
        end
        @test_throws ArgumentError SM.ControlModel(control_effectors=(EventDriven(),), control_rates=[1.0],
            control_gates=[:in_atmosphere])
        @test SM.ControlModel(control_effectors=(EventDriven(),), control_rates=[1.0]).control_gates == [:always]

        # A coast period: a whole number of the rate, and only for a gated effector.
        ctl(; rates=[PERIOD_S], gates=[:in_atmosphere], coast) = SM.ControlModel(control_effectors=(AltitudeRecorder(SM.Earth()),),
            control_rates=rates, control_gates=gates, control_coast_periods=coast)
        @test ctl(coast=[10 * PERIOD_S]).control_coast_periods == [10 * PERIOD_S]
        @test SM.ControlModel(control_effectors=(AltitudeRecorder(SM.Earth()),), control_rates=[1.0]).control_coast_periods == [Inf]
        @test_throws ArgumentError ctl(coast=[2.5 * PERIOD_S])
        @test_throws ArgumentError ctl(coast=[0.5 * PERIOD_S])
        @test_throws ArgumentError ctl(gates=[:always], coast=[10 * PERIOD_S])
        @test_throws ArgumentError ctl(coast=[10 * PERIOD_S, Inf])
        @test_throws ArgumentError SM.GuidanceModel(guidance_effectors=(r,), guidance_rates=[1.0], guidance_gates=[:in_atmosphere],
            guidance_coast_periods=[1.5])
        @test_throws ArgumentError SM.GuidanceModel(guidance_effectors=(r,), guidance_rates=[1.0], guidance_coast_periods=[2.0])
    end

    @testset "a gated clock ticks on the grid, inside the atmosphere only" begin
        planet = SM.Earth()
        gated, always = AltitudeRecorder(planet), AltitudeRecorder(planet)
        gated_guidance, always_guidance = GuidanceRecorder(Float64[]), GuidanceRecorder(Float64[])
        args = dipping_config(
            control=SM.ControlModel(control_effectors=(gated, always), control_rates=[PERIOD_S, PERIOD_S],
                control_gates=[:in_atmosphere, :always]),
            guidance=SM.GuidanceModel(guidance_effectors=(gated_guidance, always_guidance),
                guidance_rates=[PERIOD_S, PERIOD_S], guidance_gates=[:in_atmosphere, :always]))
        run_simulation(args; isolate_state=false)
        @test always.ticks == collect(PERIOD_S:PERIOD_S:(MISSION_S - PERIOD_S))   # no tick at the run's end
        @test always_guidance.ticks == always.ticks
        inside = always.altitude_m .< EI_M
        @test 5 < count(inside) < length(always.ticks) - 5          # the orbit has a pass and a coast
        @test gated.ticks == always.ticks[inside]                   # grid times, inside only, none missed
        @test all(<(EI_M), gated.altitude_m)
        @test gated_guidance.ticks == gated.ticks
    end

    @testset "a coast period ticks outside the atmosphere on its own grid" begin
        planet = SM.Earth()
        coast_every = 10
        function run_gated(coast; interval=nothing)
            gated, always = AltitudeRecorder(planet), AltitudeRecorder(planet)
            gated_guidance = GuidanceRecorder(Float64[])
            args = dipping_config(
                control=SM.ControlModel(control_effectors=(gated, always), control_rates=[PERIOD_S, PERIOD_S],
                    control_gates=[:in_atmosphere, :always], control_coast_periods=[coast, Inf]),
                guidance=SM.GuidanceModel(guidance_effectors=(gated_guidance,), guidance_rates=[PERIOD_S],
                    guidance_gates=[:in_atmosphere], guidance_coast_periods=[coast]),
                settings=s -> interval === nothing ? s : SM.SimConfig._with_fields(s; checkpoint_enabled=true,
                    checkpoint_interval_s=interval, checkpoint_directory=joinpath(mktempdir(), "checkpoints")))
            run_simulation(args; isolate_state=false)
            return (gated=gated, always=always, guidance=gated_guidance)
        end
        r = run_gated(coast_every * PERIOD_S)
        grid = r.always.ticks
        inside = r.always.altitude_m .< EI_M
        coast_grid = [t for t in grid if round(Int, t / PERIOD_S) % coast_every == 0]
        @test all(in(grid), r.gated.ticks)
        @test r.gated.ticks == sort(union(grid[inside], coast_grid))   # every pass tick, and every coast grid time
        @test r.guidance.ticks == r.gated.ticks
        @test count(!, inside) > 3 * coast_every                       # the coast is long enough to tell the grids apart
        @test all(t -> round(Int, t / PERIOD_S) % coast_every == 0, r.gated.ticks[r.gated.altitude_m .>= EI_M])
        # With no coast period the gated behavior is the old one.
        old = run_gated(Inf)
        @test old.gated.ticks == grid[inside]
        # Segment ends in the coast, in the pass, and on a coast grid time.
        for interval in (1200.0, 900.0, 600.0)
            @test run_gated(coast_every * PERIOD_S; interval).gated.ticks == r.gated.ticks
        end
    end

    @testset "a checkpointed run ticks as a run in one piece" begin
        planet = SM.Earth()
        function run_gated(; interval=nothing)
            gated = AltitudeRecorder(planet)
            args = dipping_config(
                control=SM.ControlModel(control_effectors=(gated,), control_rates=[PERIOD_S], control_gates=[:in_atmosphere]),
                guidance=SM.GuidanceModel(),
                settings=s -> interval === nothing ? s : SM.SimConfig._with_fields(s; checkpoint_enabled=true,
                    checkpoint_interval_s=interval, checkpoint_directory=joinpath(mktempdir(), "checkpoints")))
            run_simulation(args; isolate_state=false)
            return gated.ticks
        end
        whole = run_gated()
        @test !isempty(whole)
        # Segment ends fall in the coast, in the pass, and on a grid time.
        @test run_gated(interval=1200.0) == whole
        @test run_gated(interval=900.0) == whole
    end
    @testset "each spacecraft ticks by its own pass" begin
        planet = SM.Earth()
        coast_every = 10
        function run_gated(coast; interval=nothing)
            gated, always = PerSpacecraftRecorder(planet, 2), PerSpacecraftRecorder(planet, 2)
            args = two_spacecraft_config(
                control=SM.ControlModel(control_effectors=(gated, always), control_rates=[PERIOD_S, PERIOD_S],
                    control_gates=[:in_atmosphere, :always], control_coast_periods=[coast, Inf]),
                settings=s -> interval === nothing ? s : SM.SimConfig._with_fields(s; checkpoint_enabled=true,
                    checkpoint_interval_s=interval, checkpoint_directory=joinpath(mktempdir(), "checkpoints")))
            run_simulation(args; isolate_state=false)
            return (gated=gated, always=always)
        end
        old = run_gated(Inf)
        grid = old.always.ticks[1]
        @test old.always.ticks[2] == grid
        inside = [old.always.altitude_m[i] .< EI_M for i in 1:2]
        @test all(count.(inside) .> 5)
        @test !any(inside[1] .& inside[2])               # the passes do not overlap
        # No coast period: each spacecraft ticks at the grid times it is inside, though the other's pass keeps the clock running.
        @test [old.gated.ticks[i] for i in 1:2] == [grid[inside[i]] for i in 1:2]
        @test all(all(<(EI_M), old.gated.altitude_m[i]) for i in 1:2)

        # A coast period: outside, a spacecraft ticks only at the coast grid times, even while the other's pass runs the clock fast.
        coast_grid = [round(Int, t / PERIOD_S) % coast_every == 0 for t in grid]
        expected = [grid[inside[i] .| coast_grid] for i in 1:2]
        r = run_gated(coast_every * PERIOD_S)
        @test [r.gated.ticks[i] for i in 1:2] == expected
        @test all(count(!, inside[i]) > 3 * coast_every for i in 1:2)
        # Segment ends in the coast, in a pass, and on a coast grid time.
        for interval in (1200.0, 900.0, 600.0)
            c = run_gated(coast_every * PERIOD_S; interval)
            @test [c.gated.ticks[i] for i in 1:2] == expected
        end
        @test [run_gated(Inf; interval=900.0).gated.ticks[i] for i in 1:2] == [grid[inside[i]] for i in 1:2]
    end
end

end
