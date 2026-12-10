# Native probe: requires GRAM (Earth) and its SPICE kernels. Standalone:
#   julia --project=. test/probes/gram_ephemeris_hook_probes.jl
#
# The ephemeris state SpaceAGORA injects into GRAM is looked up on every density
# call of every thread. A constellation queries one epoch from all its members, so
# all but the first lookup of an epoch must be answered without the process-wide
# SPICE lock; with the lock on the hit path, threaded GRAM stopped scaling at four
# threads. This checks that a hit takes no lock, that anything else still does, and
# that both return exactly the values the uncached computation does.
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

@testset "injected ephemeris: lock-free hits, same values as the uncached computation" begin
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
