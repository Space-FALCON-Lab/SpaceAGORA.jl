module EphemerisInterpolationTests

# Accuracy of the sampled ephemeris tables the right-hand side reads at stage
# times between samples (src/models/dynamics/effectors/perturbations/
# ephemeris_interpolation.jl). The synthetic testset needs no kernels and pins
# the order of the fit; the SPICE testset measures the default 30 s spacing
# against direct SPICE for the Sun and Moon positions and for the Earth, Mars
# and Moon body-fixed frames, over three days.

using Test
using LinearAlgebra
using StaticArrays
using Random
using SpaceAGORA
using SpaceAGORA.SimulationModel

const SM_EI = SpaceAGORA.SimulationModel
const SE_EI = SpaceAGORA.SimulationEngine
const PE_EI = SM_EI.DynamicEffectors.PerturbationEffectors
const EM_EI = SM_EI.EphemeridesModels

const EI_SPICE_PATH = normpath(joinpath(@__DIR__, "..", "..", "..", "data", "GRAMSuite.jl", "GRAM Suite 2.0", "SPICE"))
const EI_DT_S = 30.0
const EI_SPAN_S = 3 * 86400.0

# Angle (rad) of the rotation taking `a` to `b`, from ||R - I||_F = 2 sqrt(2) sin(angle / 2).
# (acos of the trace is useless below ~1e-8 rad: it rounds at sqrt(eps).)
ei_rotation_angle(a, b) = 2 * asin(min(1.0, norm(a * b' - I) / (2 * sqrt(2.0))))

@testset "ephemeris table interpolation" begin

    @testset "the fit is cubic: error falls 16x when the spacing halves" begin
        # A circular orbit sampled at spacing h; the interpolation error at
        # mid-segment of an interior segment scales as h^4.
        radius, rate = 3.84e8, 2.66e-6
        orbit(et) = SVector{3, Float64}(radius * cos(rate * et), radius * sin(rate * et), 0.2 * radius * sin(0.5 * rate * et))
        function worst_error(h)
            ets = collect(0.0:h:40h)
            cache = SM_EI.SRPSunEphemerisCache(ets, orbit.(ets))
            return maximum(norm(PE_EI._srp_sun_position_from_cache_j2000_m(cache, et) - orbit(et))
                           for et in (ets[idx] + f * h for idx in 1:40, f in (0.1, 0.5, 0.9)))
        end
        coarse, fine = worst_error(3.0e4), worst_error(1.5e4)
        @test 12 < coarse / fine < 20
        # The first and last segments are cubic too (a linear fit there would be
        # ~1000x worse): their window is one-sided, so the error is of the same
        # order as inside.
        ets = collect(0.0:3.0e4:2.4e6)
        cache = SM_EI.SRPSunEphemerisCache(ets, orbit.(ets))
        for et in (0.5 * 3.0e4, last(ets) - 0.5 * 3.0e4)
            @test norm(PE_EI._srp_sun_position_from_cache_j2000_m(cache, et) - orbit(et)) < 3 * coarse
        end
        # Samples are reproduced exactly.
        @test PE_EI._srp_sun_position_from_cache_j2000_m(cache, ets[7]) == orbit(ets[7])
    end

    @testset "a spin about z is followed to the fit's order, across a quaternion sign flip" begin
        rate = 7.2921159e-5
        quat(et) = SVector{4, Float64}(0.0, 0.0, sin(0.5 * rate * et), cos(0.5 * rate * et))
        ets = collect(0.0:30.0:600.0)
        qs = [isodd(k) ? -quat(et) : quat(et) for (k, et) in pairs(ets)]   # alternating signs: same rotations
        cache = SM_EI.PlanetFrameEphemerisCache(ets, qs)
        for et in (7.0, 123.4, 299.9, 595.0)
            @test ei_rotation_angle(PE_EI._planet_lpi_from_cache(cache, et), SM_EI.rot(quat(et))) < 1e-12
        end
        @test PE_EI._planet_lpi_from_cache(cache, -1.0) === nothing
    end

    @testset "a table's samples do not depend on the run's length, so a resumed run reads the same values" begin
        # A leg that ends at a checkpoint (300 s) and a longer run (500 s) over
        # the same start epoch: every time up to the leg's end reads the same
        # four samples, including in the last segment before the end, where a
        # table clamped to the end would shift its window.
        dt = 30.0
        orbit(et) = SVector{3, Float64}(3.84e8 * cos(2.66e-6 * et), 3.84e8 * sin(2.66e-6 * et), 1.0e6 * et^2 * 1e-9)
        table(span) = (n = SE_EI._nbody_ephemeris_cache_sample_count(span, dt);
                       ets = [100.0 + (i - 1) * dt for i in 1:n];
                       SM_EI.SRPSunEphemerisCache(ets, orbit.(ets)))
        leg, full = table(300.0), table(500.0)
        @test leg.ets == full.ets[1:length(leg.ets)]
        @test last(leg.ets) >= 100.0 + 300.0 + dt
        for t in 0.0:7.0:300.0
            @test PE_EI._srp_sun_position_from_cache_j2000_m(leg, 100.0 + t) ===
                  PE_EI._srp_sun_position_from_cache_j2000_m(full, 100.0 + t)
        end
    end

    spice_available = isdir(EI_SPICE_PATH)
    spice_available || @info "SPICE kernels absent; skipping the interpolation-versus-SPICE testset" EI_SPICE_PATH

    spice_available && @testset "default 30 s tables against direct SPICE" begin
        rng = MersenneTwister(20261215)
        et_start = 7.0e8                       # 2022-10-04, inside every kernel used here
        probes = et_start .+ EI_SPAN_S .* rand(rng, 4000)
        # A LEO point for the relative third-body acceleration.
        leo = SVector{3, Float64}(6.9e6, 1.0e5, 2.0e5)

        # (planet constructor, primary name, third bodies)
        cases = (
            (SM_EI.Earth, "earth", ["sun", "moon"]),
            (SM_EI.Mars, "mars", ["sun", "jupiter"]),
            (SM_EI.Moon, "moon", ["sun", "earth"]),
        )
        for (make_planet, primary_name, bodies) in cases
            planet = make_planet("", EI_SPICE_PATH)
            primary = PE_EI._spice_query_name(primary_name)
            names = [PE_EI._spice_query_name(b) for b in bodies]
            cache = SE_EI._build_nbody_ephemeris_cache(primary, names, et_start, EI_SPAN_S, EI_DT_S)

            # Per body: the position error relative to the body's distance
            # (the double-precision floor is a few 1e-16), and the error of the
            # body's perturbing acceleration on a LEO point in m/s^2, with the
            # body's real GM.
            for (k, name) in pairs(names)
                mu = PE_EI._resolve_third_body_mu(bodies[k])
                accel(pos) = mu * ((pos - leo) / norm(pos - leo)^3 - pos / norm(pos)^3)
                worst_rel_pos = 0.0
                worst_accel = 0.0
                for et in probes
                    direct = EM_EI.spice_position_j2000_m(name, et, primary)
                    interpolated = PE_EI._nbody_body_position_from_cache_j2000_m(cache, et, name, primary)
                    worst_rel_pos = max(worst_rel_pos, norm(interpolated - direct) / norm(direct))
                    worst_accel = max(worst_accel, norm(accel(interpolated) - accel(direct)))
                end
                @info "third-body table error" primary body = name max_relative_position_error = worst_rel_pos max_accel_error_m_s2 = worst_accel
                @test worst_rel_pos < 2e-15
                @test worst_accel < 1e-16
            end

            spice = SM_EI.SpiceEphemeridesModel()
            n = SE_EI._nbody_ephemeris_cache_sample_count(EI_SPAN_S, EI_DT_S)
            ets = [et_start + (i - 1) * EI_DT_S for i in 1:n]
            qs = [SM_EI.dcm_to_quaternion(EM_EI.ephemerides_frame_lpi(spice, planet, et)) for et in ets]
            frame_cache = SM_EI.PlanetFrameEphemerisCache(ets, qs)
            worst_angle = maximum(
                ei_rotation_angle(PE_EI._planet_lpi_from_cache(frame_cache, et), EM_EI.ephemerides_frame_lpi(spice, planet, et))
                for et in probes)
            @info "planet-frame table error" primary max_rotation_error_rad = worst_angle
            @test worst_angle < 1e-10
        end
    end

    spice_available && @testset "direct SPICE calls are counted" begin
        planet = SM_EI.Earth("", EI_SPICE_PATH)
        EM_EI.reset_direct_spice_call_counts!()
        @test EM_EI.direct_spice_call_counts() == (spkpos=0, pxform=0)
        EM_EI.spice_position_j2000_m("sun", 7.0e8, "earth")
        EM_EI.ephemerides_frame_lpi(SM_EI.SpiceEphemeridesModel(), planet, 7.0e8)
        EM_EI.ephemerides_frame_lpi(SM_EI.SimpleEphemeridesModel(), planet, 7.0e8)   # no SPICE
        @test EM_EI.direct_spice_call_counts() == (spkpos=1, pxform=1)
        sxform_before = SM_EI.FrameTransforms._DIRECT_SXFORM_CALLS[]
        SM_EI.FrameTransforms.r_intor_p!(SVector(7.0e6, 0.0, 0.0), SVector(0.0, 7.5e3, 0.0), planet, 7.0e8)
        @test SM_EI.FrameTransforms._DIRECT_SXFORM_CALLS[] == sxform_before + 1
        EM_EI.reset_direct_spice_call_counts!()
        @test EM_EI.direct_spice_call_counts() == (spkpos=0, pxform=0)
    end
end

end # module
