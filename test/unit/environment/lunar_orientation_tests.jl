# The Moon's body-fixed frame follows the planetary SPK that is loaded. The
# kernel pool is process-global, so each planetary kernel gets its own process.
module LunarOrientationTests

using Test
using SpaceAGORA

const Planets = SpaceAGORA.SimulationModel.Planets
const EM = SpaceAGORA.SimulationModel.EphemeridesModels
const REPO_ROOT = normpath(joinpath(@__DIR__, "..", "..", ".."))
const SPICE_PATH = joinpath(REPO_ROOT, "data", "GRAMSuite.jl", "GRAM Suite 2.0", "SPICE")

@testset "lunar orientation follows the planetary kernel name" begin
    orientation(name) = Planets._lunar_orientation_for(name)
    for name in ("de421.bsp", "spk/planets/de421.bsp", "/tmp/DE421.BSP")
        @test (orientation(name).frame, orientation(name).exact) == ("MOON_PA_DE421", true)
    end
    for name in ("de440.bsp", "de440s.bsp", "de440_GRAM.bsp")
        o = orientation(name)
        @test (o.bpc, o.fk, o.fk_in_repo, o.frame, o.exact) ==
              ("spk/satellites/moon_pa_de440_200625.bpc", "moon_de440_250416.tf", true, "MOON_PA_DE440", true)
    end
    for (name, exact) in (("de403.bsp", true), ("de405.bsp", false))
        o = orientation(name)
        @test (o.bpc, o.fk, o.frame, o.exact) ==
              ("spk/satellites/moon_pa_de403_1950-2198.bpc", "tf/moon_060721.tf", "MOON_PA_DE403", exact)
    end
    # No NAIF lunar PCK exists for these. DE430 takes DE421's, which NAIF says it
    # agrees with, silently; unknown files keep DE421 and DE442 uses DE440, both warned.
    @test (orientation("de430.bsp").frame, orientation("de430.bsp").exact) == ("MOON_PA_DE421", true)
    @test (orientation("custom_ephemeris.bsp").frame, orientation("custom_ephemeris.bsp").exact) == ("MOON_PA_DE421", false)
    @test (orientation("de442s.bsp").frame, orientation("de442s.bsp").exact) == ("MOON_PA_DE440", false)
end

@testset "every mapped kernel exists" begin
    for name in ("de403", "de421", "de440")
        o = Planets._lunar_orientation_for(name * ".bsp")
        @test isfile(joinpath(SPICE_PATH, o.bpc))
        @test isfile(joinpath(o.fk_in_repo ? joinpath(REPO_ROOT, "data", "planets", "spice") : SPICE_PATH, o.fk))
    end
end

# Prints the frame each of the three lookups returns and whether pxform to it
# works at a 2020s epoch.
const PROBE = """
using SpaceAGORA, SPICE
const SM = SpaceAGORA.SimulationModel
SM.Planets.Moon("", $(repr(SPICE_PATH)))
moon = (name = "Moon",)
frames = (SM.FrameTransforms._spice_body_fixed_frame(moon),
          SM.EphemeridesModels._spice_body_fixed_frame(moon),
          SM.Planets._spice_body_fixed_frame("Moon"))
rotation = pxform("J2000", frames[1], utc2et("2025-06-01T00:00:00"))
println("RESULT ", join(frames, ","), " ", all(isfinite, rotation))
"""

function run_probe(kernel_relpath)
    kernel_env = isnothing(kernel_relpath) ? "SPACEAGORA_SPICE_PLANETARY_KERNEL_RELPATH" => nothing :
                 "SPACEAGORA_SPICE_PLANETARY_KERNEL_RELPATH" => kernel_relpath
    err = IOBuffer()
    out = withenv(kernel_env) do
        cmd = `$(Base.julia_cmd()) --startup-file=no --project=$(dirname(Base.active_project())) -e $PROBE`
        read(pipeline(ignorestatus(cmd); stderr = err), String)
    end
    log = String(take!(err))
    # A failed subprocess surfaces its stderr through the result comparison.
    return occursin("RESULT ", out) ? strip(last(split(out, "RESULT "))) : log, log
end

@testset "Moon frame in a fresh process" begin
    result, log = run_probe("spk/planets/de421.bsp")
    @test result == "MOON_PA_DE421,MOON_PA_DE421,MOON_PA_DE421 true"
    @test !occursin("No NAIF lunar orientation kernel", log)

    result, log = run_probe("spk/planets/de440s.bsp")
    @test result == "MOON_PA_DE440,MOON_PA_DE440,MOON_PA_DE440 true"
    @test !occursin("No NAIF lunar orientation kernel", log)

    result, log = run_probe(nothing)  # the default planetary kernel, DE430
    @test result == "MOON_PA_DE421,MOON_PA_DE421,MOON_PA_DE421 true"
    @test !occursin("No NAIF lunar orientation kernel", log)
end

@testset "Moon frame lookup does not allocate" begin
    lookup_many(n) = begin
        planet = (name = "Moon",)
        frame = ""
        for _ in 1:n
            frame = EM._spice_body_fixed_frame(planet)
        end
        frame
    end
    lookup_many(2)
    @test @allocated(lookup_many(4096)) == 0
end

end # module LunarOrientationTests
