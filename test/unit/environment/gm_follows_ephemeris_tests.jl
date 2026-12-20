# A body's GM comes from the central body's gravity file when one is loaded,
# otherwise from the GM kernel of the loaded planetary ephemeris. Third-body GMs
# always follow the ephemeris. The kernel pool is process-global, so each
# planetary kernel gets its own process.
module GMFollowsEphemerisTests

using Test
using SpaceAGORA

const SM = SpaceAGORA.SimulationModel
const Planets = SM.Planets
const REPO_ROOT = normpath(joinpath(@__DIR__, "..", "..", ".."))
const SPICE_PATH = joinpath(REPO_ROOT, "data", "GRAMSuite.jl", "GRAM Suite 2.0", "SPICE")
const GM_DIR = joinpath(REPO_ROOT, "data", "planets", "spice")
const HAVE_SPICE = isfile(joinpath(SPICE_PATH, "pck", "pck00011.tpc"))

# GM of NAIF body `id` in m^3/s^2 from a text kernel, e.g. BODY301_GM.
function kernel_gm(file, id)
    m = match(Regex("BODY$(id)_GM\\s*=\\s*\\(\\s*([-+0-9.eEdD]+)"), read(joinpath(GM_DIR, file), String))
    return parse(Float64, replace(m[1], 'D' => 'e', 'd' => 'e')) * 1e9
end

@testset "GM kernel follows the DE number" begin
    for name in ("de430.bsp", "de431.bsp", "spk/planets/de430.bsp")
        @test Planets._gm_kernel_name(name) == "gm_de431.tpc"
    end
    for name in ("de440.bsp", "de440s.bsp", "de440_GRAM.bsp", "de441.bsp")
        @test Planets._gm_kernel_name(name) == "gm_de440.tpc"
    end
    @test Planets._gm_kernel_name("de403.bsp") == "de_403_masses.tpc"
    # No GM kernel for these: DE421 and DE442 have none from NAIF, DE405 is not DE403.
    for name in ("de421.bsp", "de405.bsp", "de442s.bsp", "custom.bsp")
        @test Planets._gm_kernel_name(name) === nothing
    end
    @test isfile(joinpath(GM_DIR, "gm_de431.tpc")) && isfile(joinpath(GM_DIR, "gm_de440.tpc"))
end

# Prints the Moon, Earth and Mars planet GMs and the Moon, Earth and Sun third-body GMs.
const PROBE = """
using SpaceAGORA
const SM = SpaceAGORA.SimulationModel
const PE = SM.DynamicEffectors.PerturbationEffectors
planets = (SM.Planets.Moon("", $(repr(SPICE_PATH))), SM.Planets.Earth("", $(repr(SPICE_PATH))),
           SM.Planets.Mars("", $(repr(SPICE_PATH))))
third = (PE._resolve_third_body_mu("Moon"), PE._resolve_third_body_mu("Earth"), PE._resolve_third_body_mu("Sun"))
println("RESULT ", join(vcat([p.μ for p in planets], collect(third)), ","))
"""

function run_probe(kernel_relpath)
    kernel_env = "SPACEAGORA_SPICE_PLANETARY_KERNEL_RELPATH" => kernel_relpath
    err = IOBuffer()
    out = withenv(kernel_env) do
        cmd = `$(Base.julia_cmd()) --startup-file=no --project=$(dirname(Base.active_project())) -e $PROBE`
        read(pipeline(ignorestatus(cmd); stderr = err), String)
    end
    log = String(take!(err))
    occursin("RESULT ", out) || return nothing, log
    return parse.(Float64, split(strip(last(split(out, "RESULT "))), ',')), log
end

if HAVE_SPICE
    @testset "planet and third-body GMs come from the matching GM kernel" begin
        for (relpath, gm_file) in (("spk/planets/de440s.bsp", "gm_de440.tpc"), (nothing, "gm_de431.tpc"))
            gms, log = run_probe(relpath)
            @test gms !== nothing
            gms === nothing && (@info log; continue)
            expected_planets = [kernel_gm(gm_file, 301), kernel_gm(gm_file, 399), kernel_gm(gm_file, 499)]
            # SPICE parses the kernel's decimal text with its own rounding.
            @test gms[1:3] ≈ expected_planets rtol=1e-13
            @test gms[4:6] ≈ [kernel_gm(gm_file, 301), kernel_gm(gm_file, 399), kernel_gm(gm_file, 10)] rtol=1e-13
            @test !occursin("No GM kernel matches", log)
        end
    end

    @testset "an unmatched DE keeps the built-in GMs and warns once per body" begin
        gms, log = run_probe("spk/planets/de421.bsp")
        @test gms !== nothing
        if gms !== nothing
            @test gms[2] == Planets.EARTH_MU_M3S2
            @test gms[3] == Planets.MARS_MU_M3S2
            @test gms[1] == 4.902799e12  # de_403_masses.tpc BODY301_GM, the pre-existing Moon value
            @test gms[4:6] == [4.9028005821478e12, Planets.EARTH_MU_M3S2, 1.32712440041279419e20]
            for body in ("Moon", "Earth", "Mars")
                @test count("No GM kernel matches de421.bsp for $body;", log) == 1
            end
        end
    end
else
    @info "SPICE kernels not linked; skipping the GM-follows-ephemeris tests"
end

end # module GMFollowsEphemerisTests
