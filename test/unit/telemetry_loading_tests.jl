module TelemetryLoadingTests

using Test
using SpaceAGORA
using DataFrames
using CSV
using StaticArrays
using LinearAlgebra

const TV = SpaceAGORA.TelemetryVerification
const SM = SpaceAGORA.SimulationModel

# Circular-orbit rows (radius 7000 km, 100 s apart) with a radial velocity that
# alternates sign every `half` rows, so apsides are known.
function _rows(; n=9)
    t = collect(0.0:100.0:(100.0 * (n - 1)))
    return DataFrame(time=t, sc1_pos_1=7.0e6 .* ones(n), sc1_pos_2=zeros(n), sc1_pos_3=zeros(n),
        sc1_vel_1=zeros(n), sc1_vel_2=7.5e3 .* ones(n), sc1_vel_3=zeros(n))
end

function _time_aligned_cfg(path; kwargs...)
    return TV.TimeAlignedScenarioConfig(;
        name="loader", planet_name="earth", telemetry_path=path,
        telemetry_time_col="t", telemetry_altitude_col="alt",
        telemetry_x_col="x", telemetry_y_col="y", telemetry_z_col="z",
        max_points_quick=10, max_points_full=10, min_eval_points=1,
        units_x="s", units_y=Dict{String, String}(),
        tolerances_quick=Dict{String, TV.EventTolerance}(),
        tolerances_full=Dict{String, TV.EventTolerance}(),
        initial_time=SM.InitialTime(year=2020, month=1, day=1),
        spacecraft=TV.SpacecraftConfig(bus_dims=(1.0, 1.0, 1.0), panel_dims=(0.1, 0.2, 0.3),
            bus_mass_kg=500.0, panel_mass_each_kg=0.0, panel_offset_y_m=0.5, prop_mass_kg=10.0, id=1),
        gravity_model=:inverse_squared, EI_km=100.0, kwargs...)
end

@testset "frame names and the fallback wrapper" begin
    @test TV._planet_fixed_frame_name(" Earth ") == "ITRF93"
    @test TV._planet_fixed_frame_name("mars") == "IAU_MARS"
    @test TV._planet_fixed_frame_fallback_name("EARTH") == "IAU_EARTH"
    @test TV._planet_fixed_frame_fallback_name("mars") === nothing

    tried = String[]
    ok = TV._with_planet_fixed_frame("earth") do frame
        push!(tried, frame)
        frame == "ITRF93" && error("no kernel")
        return frame
    end
    @test ok == "IAU_EARTH" && tried == ["ITRF93", "IAU_EARTH"]
    @test_throws ErrorException TV._with_planet_fixed_frame(f -> error("boom"), "mars")
end

@testset "column and vector conversion" begin
    @test TV._to_float_vector([1, 2, 3], "ctx") == [1.0, 2.0, 3.0]
    err = try; TV._to_float_vector([1.0, missing], "ctx"); catch e; e; end
    @test err isa ArgumentError && occursin("ctx at index 2", err.msg)
    df = DataFrame(b=[1, 2])
    @test TV._require_column(df, ["a", "b"], "c") == [1.0, 2.0]
    err = try; TV._require_column(df, ["a", "z"], "c"); catch e; e; end
    @test err isa ArgumentError && occursin("Tried: a, z", err.msg)
end

@testset "_extract_extrema_series input checks and altitude modes" begin
    @test_throws ArgumentError TV._extract_extrema_series(_rows(n=2), (Rp_e=6.378e6,), :vacuum)
    @test_throws ArgumentError TV._extract_extrema_series(_rows(), (Rp_e=6.378e6,), :bogus)
    df = select(_rows(), Not(:sc1_pos_1))
    @test_throws ArgumentError TV._extract_extrema_series(df, (Rp_e=6.378e6,), :vacuum)

    # Alternate column names are accepted.
    renamed = rename(_rows(), "sc1_pos_1" => "sc1_position_1", "sc1_vel_2" => "sc1_velocity_2")
    ref = TV._extract_extrema_series(_rows(), (Rp_e=6.378e6,), :vacuum)
    alt = TV._extract_extrema_series(renamed, (Rp_e=6.378e6,), :vacuum)
    @test alt.peri.altitude == ref.peri.altitude

    # :oblate takes the altitude from the planet model; event times do not depend on it.
    planet = SM.make_no_gram_planet(:mars)
    rp = planet.Rp_e + 200e3
    n = 7
    df = DataFrame(time=collect(0.0:600.0:(600.0 * (n - 1))),
        sc1_pos_1=[rp, rp + 1e4, rp + 2e4, rp + 1e4, rp, rp + 1e4, rp + 2e4], sc1_pos_2=zeros(n), sc1_pos_3=zeros(n),
        sc1_vel_1=[-5.0, 5.0, 5.0, -5.0, -5.0, 5.0, 5.0], sc1_vel_2=fill(3.0e3, n), sc1_vel_3=zeros(n))
    vac = TV._extract_extrema_series(df, planet, :vacuum)
    obl = TV._extract_extrema_series(df, planet, :oblate;
        ephemerides_model=SM.SimpleEphemeridesModel(), et_start=0.0)
    @test length(obl.peri.altitude) == length(vac.peri.altitude) >= 1
    @test all(isfinite, obl.peri.altitude)
    @test obl.peri.time_s == vac.peri.time_s && obl.apo.time_s == vac.apo.time_s   # same events, altitude only differs
end

@testset "_extract_extrema_series falls back to altitude minima and maxima" begin
    # Radial velocity never changes sign, so the sign-change pass finds nothing; the
    # altitude profile has a minimum at row 3 and a maximum at row 6 (1000 s apart).
    r = [7.0e6, 6.9e6, 6.8e6, 6.9e6, 7.0e6, 7.1e6, 7.0e6, 6.95e6]
    n = length(r)
    df = DataFrame(time=collect(0.0:500.0:(500.0 * (n - 1))), sc1_pos_1=r, sc1_pos_2=zeros(n),
        sc1_pos_3=zeros(n), sc1_vel_1=zeros(n), sc1_vel_2=fill(7.5e3, n), sc1_vel_3=zeros(n))
    s = TV._extract_extrema_series(df, (Rp_e=6.378e6,), :vacuum)
    @test s.peri.time_s == [1000.0] && s.peri.altitude ≈ [(6.8e6 - 6.378e6) * 1e-3]
    @test s.apo.time_s == [2500.0] && s.apo.altitude ≈ [(7.1e6 - 6.378e6) * 1e-3]
    @test s.peri.speed_kmps == [7.5] && s.apo.orbit == [1.0]

    # An anchor straddling the minimum masks it but keeps the event.
    m = TV._extract_extrema_series(df, (Rp_e=6.378e6,), :vacuum; anchor_times_s=[1000.0])
    @test length(m.peri.altitude) == 1 && isnan(m.peri.altitude[1]) && isnan(m.peri.time_s[1])
    @test isfinite(m.apo.altitude[1])

    # Two minima closer than the separation keep the lower one.
    r2 = [7.0e6, 6.9e6, 6.95e6, 6.85e6, 7.0e6, 7.2e6, 7.0e6]
    n2 = length(r2)
    df2 = DataFrame(time=collect(0.0:100.0:(100.0 * (n2 - 1))), sc1_pos_1=r2, sc1_pos_2=zeros(n2),
        sc1_pos_3=zeros(n2), sc1_vel_1=zeros(n2), sc1_vel_2=fill(7.5e3, n2), sc1_vel_3=zeros(n2))
    s2 = TV._extract_extrema_series(df2, (Rp_e=6.378e6,), :vacuum)
    @test s2.peri.time_s == [300.0] && s2.peri.altitude ≈ [(6.85e6 - 6.378e6) * 1e-3]
    @test s2.apo.time_s == [500.0]
end

@testset "sign-change pass keeps the more extreme of two close events" begin
    # Two periapsis crossings 300 s apart: the later one is lower and replaces the first.
    n = 7
    rdot = [-1.0, 1.0, 1.0, -1.0, 1.0, 1.0, 1.0]
    r = [7.0e6, 7.0e6, 7.1e6, 7.1e6, 6.8e6, 7.0e6, 7.2e6]
    df = DataFrame(time=collect(0.0:100.0:600.0), sc1_pos_1=r, sc1_pos_2=zeros(n), sc1_pos_3=zeros(n),
        sc1_vel_1=rdot, sc1_vel_2=zeros(n), sc1_vel_3=zeros(n))
    s = TV._extract_extrema_series(df, (Rp_e=6.378e6,), :vacuum)
    @test length(s.peri.altitude) == 1
    @test s.peri.time_s == [350.0]                      # midway between rows 4 and 5
    @test s.peri.altitude ≈ [(6.95e6 - 6.378e6) * 1e-3]
    @test s.apo.time_s == [250.0]
end

@testset "_load_telemetry_curve loads, truncates and validates" begin
    mktempdir() do dir
        p = joinpath(dir, "curve.arrow")
        TV.Arrow.write(p, DataFrame(orbit=[1, 2, 3], altitude=[10.0, 20.0, 30.0]))
        # Rows are written in orbit order: sort! cannot permute Arrow's read-only memory-mapped columns.
        c = TV._load_telemetry_curve(p, 0)
        @test c.orbit == [1.0, 2.0, 3.0] && c.altitude == [10.0, 20.0, 30.0]
        c2 = TV._load_telemetry_curve(p, 2)
        @test c2.orbit == [1.0, 2.0] && c2.altitude == [10.0, 20.0]
        bad = joinpath(dir, "bad.arrow")
        TV.Arrow.write(bad, DataFrame(orbit=[1, 2], height=[1.0, 2.0]))
        @test_throws AssertionError TV._load_telemetry_curve(bad, 0)
    end
end

@testset "_differentiate_series" begin
    t = [0.0, 1.0, 2.0, 4.0]
    @test TV._differentiate_series(2.0 .* t, t) ≈ fill(2.0, 4)
    @test TV._differentiate_series([0.0, 1.0, 4.0, 16.0], t) ≈ [1.0, 2.0, 15.0 / 3, 6.0]
    @test_throws ArgumentError TV._differentiate_series([1.0, 2.0], [0.0])
    @test_throws ArgumentError TV._differentiate_series([1.0], [0.0])
end

@testset "_sun_unit_vector_j2000" begin
    it = SM.InitialTime(year=2000, month=3, day=20, hour=12)
    s = TV._sun_unit_vector_j2000(it, 0.0)
    @test norm(s) ≈ 1.0
    @test s[1] > 0.99 && abs(s[3]) < 0.02          # near the March equinox
    summer = TV._sun_unit_vector_j2000(SM.InitialTime(year=2000, month=6, day=21, hour=12), 0.0)
    @test summer[3] ≈ sind(23.44) atol = 0.01
    @test TV._sun_unit_vector_j2000(it, 86400.0) ≈ TV._sun_unit_vector_j2000(
        SM.InitialTime(year=2000, month=3, day=21, hour=12), 0.0)
end

@testset "_extract_extrema_from_time_aligned_telemetry" begin
    t = collect(0.0:100.0:800.0)
    alt = [10.0, 5.0, 10.0, 15.0, 10.0, 5.0, 10.0, 15.0, 10.0]
    speed = collect(1.0:9.0)
    s = TV._extract_extrema_from_time_aligned_telemetry(t, alt, 150.0; speed_kmps=speed)
    @test s.peri.time_s == [100.0, 500.0] && s.peri.altitude == [5.0, 5.0]
    @test s.apo.time_s == [300.0, 700.0] && s.apo.speed_kmps == [4.0, 8.0]
    @test s.peri.orbit == [1.0, 2.0]
    @test all(isnan, TV._extract_extrema_from_time_aligned_telemetry(t, alt, 150.0).peri.speed_kmps)

    # Within the separation the deeper minimum replaces the earlier one.
    a2 = [10.0, 6.0, 8.0, 5.0, 10.0, 15.0, 10.0]
    s2 = TV._extract_extrema_from_time_aligned_telemetry(collect(0.0:100.0:600.0), a2, 500.0)
    @test s2.peri.time_s == [300.0] && s2.peri.altitude == [5.0]
    a3 = [10.0, 14.0, 12.0, 15.0, 10.0, 5.0, 10.0]
    s3 = TV._extract_extrema_from_time_aligned_telemetry(collect(0.0:100.0:600.0), a3, 500.0)
    @test s3.apo.time_s == [300.0] && s3.apo.altitude == [15.0]

    @test_throws ArgumentError TV._extract_extrema_from_time_aligned_telemetry(t, alt[1:8], 150.0)
    @test_throws ArgumentError TV._extract_extrema_from_time_aligned_telemetry([0.0, 1.0], [1.0, 2.0], 1.0)
    @test_throws ArgumentError TV._extract_extrema_from_time_aligned_telemetry(t, alt, 150.0; speed_kmps=[1.0])
    @test_throws ArgumentError TV._extract_extrema_from_time_aligned_telemetry(t, collect(1.0:9.0), 150.0)
    @test_throws ArgumentError TV._extract_extrema_from_time_aligned_telemetry(t, collect(9.0:-1.0:1.0), 150.0)
    only_peri = [10.0, 5.0, 10.0, 11.0, 12.0]
    @test_throws ArgumentError TV._extract_extrema_from_time_aligned_telemetry(collect(0.0:1.0:4.0), only_peri, 1.0)
end

@testset "_load_time_aligned_telemetry" begin
    mktempdir() do dir
        p = joinpath(dir, "ta.arrow")
        # Rows deliberately unsorted; position is linear in time (0.01 km/s).
        t = [300.0, 100.0, 200.0, 400.0]
        df = DataFrame(t=t, alt=[3.0, 1.0, 2.0, 4.0], x=7000.0 .+ t ./ 100, y=zeros(4), z=zeros(4),
            vx=[0.3, 0.1, 0.2, 0.4], vy=zeros(4), vz=zeros(4),
            xic=[3.0, 1.0, 2.0, 4.0], yic=zeros(4), zic=zeros(4),
            vxic=zeros(4), vyic=[7.3, 7.1, 7.2, 7.4], vzic=zeros(4),
            sma=[1.0, 2.0, 3.0, 4.0], ecc=fill(0.1, 4), inc=fill(5.0, 4), aop=fill(6.0, 4),
            raan=fill(7.0, 4), ta=[10.0, 11.0, 12.0, 13.0])
        TV.Arrow.write(p, df)
        cart = (; telemetry_x_ic_col="xic", telemetry_y_ic_col="yic", telemetry_z_ic_col="zic",
            telemetry_vx_ic_col="vxic", telemetry_vy_ic_col="vyic", telemetry_vz_ic_col="vzic")
        kep = (; telemetry_sma_col="sma", telemetry_ecc_col="ecc", telemetry_inc_col="inc",
            telemetry_aop_col="aop", telemetry_raan_col="raan", telemetry_ta_col="ta")
        vel = (; telemetry_vx_col="vx", telemetry_vy_col="vy", telemetry_vz_col="vz")

        d = TV._load_time_aligned_telemetry(_time_aligned_cfg(p; cart...), 0)
        @test d.time_s == [0.0, 100.0, 200.0, 300.0]
        @test d.altitude_km == [1.0, 2.0, 3.0, 4.0]
        # The IC comes from the earliest sample (original row 2), not from file order.
        @test d.x_ic_km == 1.0 && d.vy_ic_kmps == 7.1
        @test isnan(d.sma_km) && isnan(d.ta_deg)
        @test d.vx_kmps ≈ fill(0.01, 4)              # differentiated position

        d = TV._load_time_aligned_telemetry(_time_aligned_cfg(p; kep..., vel...), 2)
        @test d.time_s == [0.0, 100.0] && d.x_km == [7001.0, 7002.0]
        @test d.vx_kmps == [0.1, 0.2]                # real velocity truth, sorted and truncated
        @test (d.sma_km, d.ta_deg) == (2.0, 11.0) && d.x_ic_km === nothing

        # Illumination screen on a J2000 position along the sun line vs. opposite it.
        sun = TV._sun_unit_vector_j2000(SM.InitialTime(year=2020, month=1, day=1), 0.0)
        sg = [1.0, 1.0, -1.0, -1.0]          # two samples toward the sun, two away
        ones4 = ones(4)
        lit = DataFrame(t=[0.0, 10.0, 20.0, 30.0], alt=[1.0, 2.0, 3.0, 4.0], x=7000.0 .* sg .* sun[1],
            y=7000.0 .* sg .* sun[2], z=7000.0 .* sg .* sun[3], xic=ones4, yic=ones4, zic=ones4,
            vxic=ones4, vyic=ones4, vzic=ones4)
        pl = joinpath(dir, "lit.arrow")
        TV.Arrow.write(pl, lit)
        night = TV._load_time_aligned_telemetry(_time_aligned_cfg(pl; cart..., truth_mask=:nightside), 0)
        @test night.altitude_km == [3.0, 4.0] && night.time_s == [20.0, 30.0]   # relative to the first sample, before screening
        day = TV._load_time_aligned_telemetry(_time_aligned_cfg(pl; cart..., truth_mask=:dayside), 0)
        @test day.altitude_km == [1.0, 2.0]
        @test_throws ArgumentError TV._load_time_aligned_telemetry(
            _time_aligned_cfg(pl; cart..., truth_mask=:dayside, max_points_quick=1), 1)
        @test_throws ArgumentError TV._load_time_aligned_telemetry(
            _time_aligned_cfg(pl; cart..., truth_mask=:dayside, comparison_frame=:fixed), 0)

        # Configuration errors.
        for (kw, msg) in (
            ((; telemetry_sma_col="sma"), "all six Keplerian"),
            ((; telemetry_x_ic_col="xic"), "all six Cartesian"),
            ((; cart..., telemetry_vx_col="vx"), "all three velocity"),
            ((;), "either Cartesian IC"),
        )
            err = try; TV._load_time_aligned_telemetry(_time_aligned_cfg(p; kw...), 0); catch e; e; end
            @test err isa ArgumentError && occursin(msg, err.msg)
        end
        @test_throws ArgumentError TV._load_time_aligned_telemetry(_time_aligned_cfg(p; cart...), 1)
    end
end

# Regression: the planet a run was given is never written by the run (every
# constructor call returns a planet of its own frame), so apsis altitudes taken
# from `planet.L_PI` after the solve were computed with a zero frame and came out
# about one planet radius low. The extractor rotates each saved row at its own epoch.
@testset "oblate apsis altitudes after a solve on a fresh planet" begin
    planet = SM.make_no_gram_planet(:earth)
    rp_alt, ra_alt = 400.0e3, 1500.0e3
    root = SM.Link(root=true, m=500.0, ref_area=12.0)
    ic = SM.InitialCondition(ra=planet.Rp_e + ra_alt, rp=planet.Rp_e + rp_alt,
                             i=53.0, ω=0.0, Ω=10.0, ν=0.0)
    sc = SM.SpacecraftModel(SM.Joint[], [root], root, true, 500.0, 0.0, root.inertia, 0, 0, ic, 1)
    ephemerides = SM.SimpleEphemeridesModel()
    period = 2pi * sqrt(((2 * planet.Rp_e + rp_alt + ra_alt) / 2)^3 / planet.μ)
    mktempdir() do dir
        args = TV.make_example_config(
            planet=planet, spacecraft=sc, mission_time=2.2 * period,
            initial_time=SM.InitialTime(year=2020, month=1, day=1),
            dynamic_effectors=(SM.InverseSquaredGravityModel(),), ephemerides_model=ephemerides,
            results=true, verbose=false, results_directory=dir,
            solver_config=SM.SolverConfig(solver_mode=:tsit5, maxiters=100_000))
        SpaceAGORA.run_simulation(args; isolate_state=false, save_fields=TV._save_fields_for_study())
        # The planet a scorer holds need not be the one the solve wrote: a fresh one has no frame.
        planet = SM.make_no_gram_planet(:earth)
        @test all(iszero, planet.L_PI)
        df = CSV.read(joinpath(dir, "simulation_results.csv"), DataFrame)

        # Geodetic and spherical altitude differ by less than the planet's ~21 km flattening.
        ex = TV._extract_extrema_series(df, planet, :oblate;
            ephemerides_model=ephemerides, et_start=TV._run_et_start(args))
        ref = TV._extract_extrema_series(df, planet, :vacuum)
        @test length(ex.peri.altitude) == length(ref.peri.altitude) >= 2
        @test ex.peri.altitude ≈ ref.peri.altitude atol = 25.0
        @test ex.apo.altitude ≈ ref.apo.altitude atol = 25.0
        @test all(isapprox.(ex.peri.altitude, rp_alt * 1e-3; atol=25.0))
        @test all(isapprox.(ex.apo.altitude, ra_alt * 1e-3; atol=25.0))

        # Without a frame source the oblate altitude is an error, not a zero position.
        @test_throws ArgumentError TV._extract_extrema_series(df, planet, :oblate)
    end
end

# Taking the SPICE frame lock once per block of rows is a change in locking, not
# in values: the batch must reproduce a plain per-row loop to the last bit, and a
# long extraction must not take the lock once per row.
@testset "frame lock is held per block of rows, with per-row values unchanged" begin
    RS = SpaceAGORA.RuntimeServices
    # Building the planet furnishes the Earth kernels the SPICE frame needs.
    planet = SM.Planets.Earth("", joinpath(@__DIR__, "..", "..", "data", "GRAMSuite.jl", "GRAM Suite 2.0", "SPICE"))
    spice = SM.SpiceEphemeridesModel()
    et0 = 6.31e8  # early 2020, inside the kernel coverage
    n = 3 * TV._FRAME_LOCK_BLOCK_ROWS + 7
    E = range(0.0, 6pi; length=n)
    a, b = 8.0e6, 7.0e6
    df = DataFrame(time=collect(range(0.0, 3.0e4; length=n)),
        sc1_pos_1=a .* cos.(E), sc1_pos_2=b .* sin.(E), sc1_pos_3=0.1 .* b .* sin.(E),
        sc1_vel_1=-a .* sin.(E), sc1_vel_2=b .* cos.(E), sc1_vel_3=zeros(n))
    pos(i) = SVector{3, Float64}(df.sc1_pos_1[i], df.sc1_pos_2[i], df.sc1_pos_3[i])
    vel(i) = SVector{3, Float64}(df.sc1_vel_1[i], df.sc1_vel_2[i], df.sc1_vel_3[i])
    per_row(i) = TV._telemetry_altitude_km(pos(i), vel(i), planet, :oblate;
        ephemerides_model=spice, et=et0 + df.time[i])

    RS.reset_native_lock_stats!()
    plain = [per_row(i) for i in 1:n]
    @test RS.native_lock_stats_snapshot().sites.spice_frame.acquisitions == n

    RS.reset_native_lock_stats!()
    batched = Vector{Float64}(undef, n)
    TV._foreach_row_under_frame_lock(i -> batched[i] = per_row(i), 1:n, spice)
    @test RS.native_lock_stats_snapshot().sites.spice_frame.acquisitions == cld(n, TV._FRAME_LOCK_BLOCK_ROWS)
    @test batched == plain  # bitwise, not approximate

    # The extractor needs altitudes only at rows next to a sign change of the
    # radial velocity, and takes them at the same values as the per-row loop.
    RS.reset_native_lock_stats!()
    ex = TV._extract_extrema_series(df, planet, :oblate; ephemerides_model=spice, et_start=et0)
    @test RS.native_lock_stats_snapshot().sites.spice_frame.acquisitions < n
    rdot = [dot(pos(i), vel(i)) / norm(pos(i)) for i in 1:n]
    i = findfirst(k -> rdot[k] < 0 && rdot[k + 1] >= 0, 1:(n - 1))
    w = abs(rdot[i]) / (abs(rdot[i]) + abs(rdot[i + 1]))
    @test ex.peri.altitude[1] == (1.0 - w) * plain[i] + w * plain[i + 1]
end

end
