# Native probe: requires GRAM (Earth) and its SPICE kernels. Standalone:
#   julia --project=. test/probes/gram_ephemeris_hook_probes.jl
#
# The ephemeris state SpaceAGORA injects into GRAM is looked up on every density
# call of every thread. A constellation queries one epoch from all its members, so
# all but the first lookup of an epoch must be answered without the process-wide
# SPICE lock; with the lock on the hit path, threaded GRAM stopped scaling at four
# threads. This checks that a hit takes no lock, that anything else still does, and
# that both return exactly the values the uncached computation does. It also checks that
# the hook's one-way light time, which GRAM does not read from an injected state, does
# not change what GRAM returns.
module GRAMEphemerisHookProbes
using Test, SpaceAGORA
if Base.find_package("GRAMSuite") === nothing
    pushfirst!(LOAD_PATH, joinpath(dirname(dirname(pathof(SpaceAGORA))), "data", "GRAMSuite.jl"))
end
using GRAMSuite

const SM = SpaceAGORA.SimulationModel
const EM = SM.EnvironmentModels
const SPICE_LOCK = SpaceAGORA.RuntimeServices.SPICE_LOCK

# Whether `call` has to wait for the SPICE lock, which is held here for a second.
function takes_spice_lock(call)
    task = nothing
    blocked = lock(SPICE_LOCK) do
        task = Threads.@spawn call()
        timedwait(() -> istaskdone(task), 1.0) === :timed_out
    end
    fetch(task)
    return blocked
end

# The sampled table (SPACEAGORA_GRAM_EPHEMERIS_TABLE) answers every epoch and is not bit-identical, so the
# epoch-cache checks below run with it off and the table has its own checks after them.
@testset "injected ephemeris: lock-free hits, same values as the uncached computation" begin
  withenv("SPACEAGORA_GRAM_EPHEMERIS_TABLE" => "off") do
    SpaceAGORA.TelemetryVerification._planet_from_name("earth")
    start = SM.InitialTime(year=2020, month=1, day=1, hour=0, minute=0, second=0.0)
    model = EM.GRAMAtmosphereModel(planet_name="earth", initial_time=start)
    initial = model.core.initial_time
    hook = GRAMSuite._GRAM_EPHEMERIS_STATE_FN[]
    @test hook !== nothing
    uncached(args...) = withenv("SPACEAGORA_GRAM_EPHEMERIS_CACHE" => "off") do
        hook("earth", initial, args...)
    end

    @testset "values" begin
        for el_time in (0.0, 5.0, 1234.5), (lat, lon) in ((10.0, 20.0), (-45.0, 300.0))
            miss = hook("earth", initial, el_time, lat, lon)    # first query of this epoch
            hit = hook("earth", initial, el_time, 55.0, 123.0)   # same epoch, elsewhere
            @test miss == uncached(el_time, lat, lon)
            @test hit == uncached(el_time, 55.0, 123.0)
        end
    end

    @testset "start epoch given as another type" begin
        # Callers pass SpaceAGORA's own InitialTime as well as GRAMSuite's.
        plain = (year=2020, month=1, day=1, hour=0, minute=0, second=0.0)
        @test hook("earth", plain, 7.0, 10.0, 20.0) == uncached(7.0, 10.0, 20.0)
        @test hook("earth", plain, 7.0, 11.0, 21.0) == uncached(7.0, 11.0, 21.0)
    end

    @testset "locking" begin
        hook("earth", initial, 100.0, 1.0, 2.0)
        @test !takes_spice_lock(() -> hook("earth", initial, 100.0, 30.0, 40.0))   # another place, same epoch
        @test takes_spice_lock(() -> hook("earth", initial, 105.0, 30.0, 40.0))    # a new epoch
        hook("earth", initial, 105.0, 1.0, 2.0)
        later = SM.InitialTime(year=2020, month=1, day=1, hour=0, minute=0, second=1.0)
        other_start = EM.GRAMAtmosphereModel(planet_name="earth", initial_time=later).core.initial_time
        @test takes_spice_lock(() -> hook("earth", other_start, 105.0, 30.0, 40.0)) # a different start epoch
        # A kernel change invalidates the entry even though epoch and place are unchanged.
        hook("earth", initial, 105.0, 1.0, 2.0)
        SM.Planets._SPICE_KERNEL_POOL_GENERATION[] += UInt(1)
        @test takes_spice_lock(() -> hook("earth", initial, 105.0, 1.0, 2.0))
    end
  end
end

@testset "sampled epoch table: close to CSPICE, exact at nodes, no lock on a built span" begin
    SpaceAGORA.TelemetryVerification._planet_from_name("earth")
    start = SM.InitialTime(year=2020, month=1, day=1, hour=0, minute=0, second=0.0)
    initial = EM.GRAMAtmosphereModel(planet_name="earth", initial_time=start).core.initial_time
    hook = GRAMSuite._GRAM_EPHEMERIS_STATE_FN[]
    exact(t) = withenv("SPACEAGORA_GRAM_EPHEMERIS_TABLE" => "off", "SPACEAGORA_GRAM_EPHEMERIS_CACHE" => "off") do
        hook("earth", initial, t, 10.0, 20.0)
    end
    angle_gap(a, b) = (d = abs(a - b); min(d, abs(d - 360.0)))
    # A span boundary (1800 s), a node, and times that wander across several spans and a day.
    for t in (0.0, 30.0, 1800.0, 1799.999, 3600.5, 86_399.7, 123_456.789)
        a = hook("earth", initial, t, 10.0, 20.0)
        b = exact(t)
        @test angle_gap(a[2], b[2]) < 1e-8      # solar longitude, deg
        @test abs(a[3] - b[3]) < 1e-8           # subsolar latitude, deg
        @test angle_gap(a[4], b[4]) < 1e-8      # subsolar longitude, deg
        @test abs(a[5] - b[5]) < 1e-12          # orbital radius, au
        @test a[6] == b[6] && a[8] == b[8]      # light time and seconds per sol are constants
        @test abs(a[1] - b[1]) < 1e-9 || abs(abs(a[1] - b[1]) - 24.0) < 1e-9   # solar time, h
    end
    for t in (0.0, 1800.0, 3600.0)              # span edges are nodes at any spacing and come back as CSPICE returned them
        @test hook("earth", initial, t, 10.0, 20.0) == exact(t)
    end
    hook("earth", initial, 100.0, 1.0, 2.0)     # builds the span [0, 1800)
    @test !takes_spice_lock(() -> hook("earth", initial, 777.7, 30.0, 40.0))
    @test takes_spice_lock(() -> hook("earth", initial, 5400.5, 30.0, 40.0))   # a span not built yet
    @test_throws ArgumentError withenv(() -> hook("earth", initial, 5.0, 1.0, 2.0),
                                       "SPACEAGORA_GRAM_EPHEMERIS_TABLE" => "maybe")
end

@testset "table spacing follows the measured error" begin
    SpaceAGORA.TelemetryVerification._planet_from_name("earth")
    start = SM.InitialTime(year=2020, month=1, day=1, hour=0, minute=0, second=0.0)
    initial = EM.GRAMAtmosphereModel(planet_name="earth", initial_time=start).core.initial_time
    EXT = Base.get_extension(SpaceAGORA, :SpaceAGORAGRAMSuiteExt)
    et0 = EXT._gram_et0(EXT._gram_utc_string(initial))
    step(target) = lock(() -> EXT._gram_table_step("EARTH", et0; target_rel=target), SpaceAGORA.RuntimeServices.SPICE_LOCK)
    @test step(1.0e-12) in EXT._GRAM_TABLE_SPAN_S ./ EXT._GRAM_TABLE_SPLITS
    @test step(1.0e-3) == EXT._GRAM_TABLE_SPAN_S                 # a loose target keeps the coarsest spacing
    # A target below CSPICE's own noise cannot be met by finer nodes; the rule stops where
    # halving no longer helps instead of falling to the finest spacing.
    @test step(1.0e-30) >= step(1.0e-12) / 2^6
    @test step(1.0e-12) == step(1.0e-12)                          # deterministic: processes agree on the table
end

# The hook leaves oneWayLightTime at 0 instead of calling SPICE's ltime. GRAM skips its own
# ephemeris update when handed a state and only the profile printers read the field, so the
# density, temperature and winds must be bit-identical to those from the full light time.
# The reference hook below is the pre-change hook: the same state with ltime filled in. Were
# GRAM to start reading the field, the two passes would differ and this fails.
@testset "injected one-way light time does not reach GRAM's outputs" begin
    EXT = Base.get_extension(SpaceAGORA, :SpaceAGORAGRAMSuiteExt)
    SPICE = EXT.SPICE
    hook = GRAMSuite._GRAM_EPHEMERIS_STATE_FN[]
    function with_light_time(planet, initial, el_time, lat_deg, lon_deg)
        state = hook(planet, initial, el_time, lat_deg, lon_deg)
        et = EXT._gram_et0(EXT._gram_utc_string(initial)) + el_time
        _, howlng = lock(SPICE_LOCK) do
            SPICE.ltime(et, Int(SPICE.bodn2c(uppercase(planet))), "->", 399)
        end
        return (state[1:5]..., howlng / 60.0, state[7:end]...)
    end
    # 40 queries one second apart, 100 -> 200 km, wandering in latitude and longitude.
    pass = [(150e3 - 50e3 * cos(2pi * i / 40), deg2rad(60.0) * sin(2pi * i / 40), mod(0.3 + 0.02i, 2pi), 100.0 + i)
            for i in 0:39]
    function run_pass(planet, start)
        model = EM.GRAMAtmosphereModel(planet_name=planet, initial_time=start)
        return [EM._gram_point_density(model, q..., true) for q in pass]
    end
    for (planet, start) in (
        ("earth", SM.InitialTime(year=2020, month=1, day=1, hour=0, minute=0, second=0.0)),
        ("mars", SM.InitialTime(year=2001, month=11, day=6, hour=19, minute=0, second=32.0)),
        ("venus", SM.InitialTime(year=2020, month=1, day=1, hour=0, minute=0, second=0.0)))
        @testset "$planet" begin
            SpaceAGORA.TelemetryVerification._planet_from_name(planet)
            initial = EM.GRAMAtmosphereModel(planet_name=planet, initial_time=start).core.initial_time
            @test hook(planet, initial, 100.0, 10.0, 20.0)[6] == 0.0
            # Earth is its own receiver, so its light time is 0 and the two hooks agree there.
            planet == "earth" || @test with_light_time(planet, initial, 100.0, 10.0, 20.0)[6] > 0.0
            dropped = run_pass(planet, start)
            GRAMSuite._GRAM_EPHEMERIS_STATE_FN[] = with_light_time
            kept = try
                run_pass(planet, start)
            finally
                GRAMSuite._GRAM_EPHEMERIS_STATE_FN[] = hook
            end
            @test all(isfinite(d[1]) for d in dropped)
            @test reinterpret(UInt64, collect(Iterators.flatten((d[1], d[2], d[3]...) for d in dropped))) ==
                  reinterpret(UInt64, collect(Iterators.flatten((d[1], d[2], d[3]...) for d in kept)))
        end
    end
end
end
