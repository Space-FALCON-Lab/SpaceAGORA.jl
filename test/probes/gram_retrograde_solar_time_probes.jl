# Native probe: requires GRAM (Venus). Standalone:
#   julia --project=. test/probes/gram_retrograde_solar_time_probes.jl
#
# Venus and Uranus rotate retrograde, and GRAM counts their local solar time as
# `24 - (12 + (lon - subsolar_lon) / 15)`. SpaceAGORA computes the ephemeris itself
# and hands it to GRAM, because GRAM's own CSPICE does not work for every planet.
# The injected state has to agree with the one GRAM computes natively, or the
# east-west wind, which is keyed on solar time, comes out with the wrong sign.
# Venus is the planet where GRAM's native ephemeris works, so it is the reference.
module GRAMRetrogradeSolarTimeProbes
using Test, SpaceAGORA
if Base.find_package("GRAMSuite") === nothing
    pushfirst!(LOAD_PATH, joinpath(dirname(dirname(pathof(SpaceAGORA))), "data", "GRAMSuite.jl"))
end
using GRAMSuite

const SM = SpaceAGORA.SimulationModel
const EM = SM.EnvironmentModels
const EXT = Base.get_extension(SpaceAGORA, :SpaceAGORAGRAMSuiteExt)

solar_time(model) = Base.invokelatest(getproperty(model.core.gram, :get_ephemeris_state), model.core.gram_atmosphere).solarTime
# Points on both sides of the terminator, where the east-west wind is large and of either sign.
const POINTS = [
    (150e3, deg2rad(60.0), deg2rad(100.0), 3600.0),   # evening, wind westward
    (150e3, deg2rad(-10.0), deg2rad(280.0), 3600.0),  # morning, wind eastward
    (160e3, deg2rad(0.0), deg2rad(300.0), 50000.0),
]

@testset "Injected Venus ephemeris matches GRAM's native solar time and east-west wind" begin
    @test EXT !== nothing
    SpaceAGORA.TelemetryVerification._planet_from_name("venus")
    start = SM.InitialTime(year=2014, month=5, day=19, hour=4, minute=0, second=0.0)
    injected = EM.GRAMAtmosphereModel(planet_name="venus", initial_time=start)
    native = EM.GRAMAtmosphereModel(planet_name="venus", initial_time=start)
    hook = GRAMSuite._GRAM_EPHEMERIS_STATE_FN[]
    @test hook !== nothing
    for point in POINTS
        inj = EM._gram_point_density(injected, point..., true)
        injected_time = solar_time(injected)
        GRAMSuite._GRAM_EPHEMERIS_STATE_FN[] = nothing
        local nat, native_time
        try
            nat = EM._gram_point_density(native, point..., true)
            native_time = solar_time(native)
        finally
            GRAMSuite._GRAM_EPHEMERIS_STATE_FN[] = hook
        end
        # The two ephemerides differ by 0.02 deg in subsolar longitude (0.0014 h), so compare with a tolerance.
        @test abs(mod(injected_time - native_time + 12.0, 24.0) - 12.0) < 0.01
        @test sign(inj[3][1]) == sign(nat[3][1])
        @test isapprox(inj[3][1], nat[3][1]; atol=1.0)
        # The flip moved density in the Venus Express runs, so density is compared too; a wrong state cannot hide behind the wind.
        @test isapprox(inj[1], nat[1]; rtol=2e-3)
    end
end
end
