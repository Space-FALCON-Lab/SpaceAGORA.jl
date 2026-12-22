module TelemetryExtremaDiscontinuityTests

using Test
using SpaceAGORA
using DataFrames
using LinearAlgebra
using StaticArrays

const TV = SpaceAGORA.TelemetryVerification

const MU = 4.2828375816e13   # Mars GM [m^3/s^2]
const PLANET = (Rp_e=3.3895e6,)

_accel(r) = -MU .* r ./ norm(r)^3

function _rk4(r, v, h)
    k1r, k1v = v, _accel(r)
    k2r, k2v = v + 0.5h * k1v, _accel(r + 0.5h * k1r)
    k3r, k3v = v + 0.5h * k2v, _accel(r + 0.5h * k2r)
    k4r, k4v = v + h * k3v, _accel(r + h * k3r)
    return r + h / 6 * (k1r + 2k2r + 2k3r + k4r), v + h / 6 * (k1v + 2k2v + 2k3v + k4v)
end

# Two-body states every `dt` s (1 s RK4 substeps), starting at periapsis.
# A `burn = (row, dv)` adds dv [m/s] along velocity from that row on.
function _states(nrows, dt; burn=nothing, a=8.0e6, e=0.4)
    r = SVector(a * (1 - e), 0.0, 0.0)
    v = SVector(0.0, sqrt(MU * (2 / norm(r) - 1 / a)), 0.0)
    out = Tuple{SVector{3,Float64},SVector{3,Float64}}[]
    for k in 1:nrows
        if burn !== nothing && k == burn[1]
            v = v + burn[2] * v / norm(v)
        end
        push!(out, (r, v))
        for _ in 1:Int(dt)
            r, v = _rk4(r, v, 1.0)
        end
    end
    return out
end

function _frame(states, dt)
    n = length(states)
    return DataFrame(
        time=collect(0.0:dt:(dt * (n - 1))),
        sc1_pos_1=[s[1][1] for s in states], sc1_pos_2=[s[1][2] for s in states], sc1_pos_3=[s[1][3] for s in states],
        sc1_vel_1=[s[2][1] for s in states], sc1_vel_2=[s[2][2] for s in states], sc1_vel_3=[s[2][3] for s in states],
    )
end

# Each testset reuses one clean 60 s series whose event times fall between rows.
const DT = 60.0
const STATES = _states(1800, DT)
const CLEAN = TV._extract_extrema_series(_frame(STATES, DT), PLANET, :vacuum)

@testset "no anchors: nothing is excluded, however coarse the rows" begin
    @test length(CLEAN.apo.altitude) >= 3
    @test all(isfinite, CLEAN.apo.altitude) && all(isfinite, CLEAN.peri.altitude)
    # Mars orbit with a 100 km periapsis, 600 s and 1200 s rows, with and without a 20 m/s burn.
    rp = 3.3895e6 + 100e3
    for dt in (600.0, 1200.0), burn_dv in (nothing, 20.0)
        nrows = Int(round(4 * 21726 / dt))
        burn = burn_dv === nothing ? nothing : (nrows ÷ 4, burn_dv)
        series = TV._extract_extrema_series(_frame(_states(nrows, dt; burn=burn, e=1 - rp / 8.0e6), dt), PLANET, :vacuum)
        @test length(series.peri.altitude) >= 2 && length(series.apo.altitude) >= 2
        for ev in (series.peri, series.apo)
            @test all(isfinite, ev.altitude) && all(isfinite, ev.time_s) && all(isfinite, ev.speed_kmps)
        end
    end
end

@testset "an anchor inside an apsis bracket masks exactly that apsis" begin
    t_apo = CLEAN.apo.time_s[2]
    @test t_apo % DT != 0                       # strictly between two rows
    masked = TV._extract_extrema_series(_frame(STATES, DT), PLANET, :vacuum; anchor_times_s=[t_apo])
    @test findall(isnan, masked.apo.altitude) == [2]
    @test isnan(masked.apo.speed_kmps[2]) && isnan(masked.apo.time_s[2])
    @test all(isfinite, masked.peri.altitude)
    @test length(masked.apo.altitude) == length(CLEAN.apo.altitude)
    @test length(masked.peri.altitude) == length(CLEAN.peri.altitude)
    @test masked.apo.altitude[[1; 3:end]] == CLEAN.apo.altitude[[1; 3:end]]

    # An anchor outside the saved rows, or in no apsis bracket, masks nothing.
    far = TV._extract_extrema_series(_frame(STATES, DT), PLANET, :vacuum;
        anchor_times_s=[-10.0, 0.5 * (t_apo + CLEAN.peri.time_s[2]) ,DT * length(STATES) + 1.0])
    @test all(isfinite, far.apo.altitude) && all(isfinite, far.peri.altitude)
end

@testset "an anchor on a row masks the interval that starts at that row" begin
    # The saved row at an anchor time holds the state before the replacement, so
    # the interval [t[i], t[i+1]) is the mixed one.
    t = collect(0.0:DT:(DT * (length(STATES) - 1)))
    i = searchsortedlast(t, CLEAN.apo.time_s[2])
    at_start = TV._extract_extrema_series(_frame(STATES, DT), PLANET, :vacuum; anchor_times_s=[t[i]])
    @test findall(isnan, at_start.apo.altitude) == [2]
    at_end = TV._extract_extrema_series(_frame(STATES, DT), PLANET, :vacuum; anchor_times_s=[t[i + 1]])
    @test all(isfinite, at_end.apo.altitude) && all(isfinite, at_end.peri.altitude)
end

@testset "a lagging state replacement keeps the event count" begin
    # The simulation lags flight by 10 rows: at the last row before the first
    # apoapsis the simulation is still climbing, the flight state that replaces
    # it is already past apoapsis.
    rdot(s) = dot(s[1], s[2])
    k = findfirst(i -> rdot(STATES[i]) > 0 && rdot(STATES[i + 11]) < 0, 1:(length(STATES) - 11))
    @test k !== nothing
    replaced = vcat(STATES[1:k], STATES[(k + 11):end])
    anchor = [DT * (k - 1) + 0.5 * DT]
    jumped = TV._extract_extrema_series(_frame(replaced, DT), PLANET, :vacuum; anchor_times_s=anchor)
    @test findall(isnan, jumped.apo.altitude) == [1]
    @test all(isfinite, jumped.peri.altitude)
    @test length(jumped.apo.altitude) == length(CLEAN.apo.altitude)
    @test length(jumped.peri.altitude) == length(CLEAN.peri.altitude)
    # Without the anchor time the interpolated apoapsis is scored as if real.
    unmasked = TV._extract_extrema_series(_frame(replaced, DT), PLANET, :vacuum)
    @test all(isfinite, unmasked.apo.altitude)
end

@testset "scoring skips excluded events" begin
    tele_axis = [1.0, 2.0, 3.0, 4.0]
    tele = [100.0, 101.0, 102.0, 103.0]
    sim = [100.5, NaN, 102.5, 103.5]
    summary, errors = TV._compare_orbit_curve("t", "apo", tele_axis, tele, sim; sim_axis=tele_axis)
    @test summary.n_excluded_discontinuity == 1
    @test nrow(errors) == 3
    @test errors.telemetry_axis == [1.0, 3.0, 4.0]
    @test all(isfinite, errors.error_km)
    @test summary.mae_km ≈ 0.5 && summary.max_abs_km ≈ 0.5 && summary.bias_km ≈ 0.5
    clean, _ = TV._compare_orbit_curve("t", "apo", tele_axis, tele, [100.5, 101.5, 102.5, 103.5]; sim_axis=tele_axis)
    @test clean.n_excluded_discontinuity == 0

    # the decay diagnostic skips intervals that touch the excluded apoapsis
    orbits = collect(1.0:10.0)
    tele_decay = 400.0 .- 2.0 .* orbits
    sim_decay = 400.0 .- 2.0 .* orbits
    sim_decay[5] = NaN
    d = TV._apo_decay_diagnostic(orbits, tele_decay, orbits, sim_decay, Float64[])
    @test d.drag_decay_ratio_median ≈ 1.0
    @test d.drag_decay_n < 9
end

@testset "the scenario's anchor times reach the extractor" begin
    planet = SpaceAGORA.SimulationModel.make_no_gram_planet(:mars)
    t_apo = CLEAN.apo.time_s[2]
    mktempdir() do dir
        n = length(CLEAN.apo.altitude)
        for ev in ("peri", "apo")
            TV.Arrow.write(joinpath(dir, "$ev.arrow"), DataFrame(orbit=collect(1.0:n), altitude=fill(1000.0, n) .+ collect(1.0:n)))
        end
        function scenario(anchored)
            return TV.OrbitEventsScenarioConfig(
                name="anchor_threading", planet_name="mars",
                telemetry_peri_path=joinpath(dir, "peri.arrow"), telemetry_apo_path=joinpath(dir, "apo.arrow"),
                target_orbits_quick=2, target_orbits_full=3,
                compare_points_quick=n, compare_points_full=n, min_eval_points=1,
                units_x="orbit", units_y=Dict("peri" => "km", "apo" => "km"),
                tolerances_quick=Dict{String, TV.EventTolerance}(),
                tolerances_full=Dict{String, TV.EventTolerance}(),
                initial_time=SpaceAGORA.SimulationModel.InitialTime(year=2020, month=1, day=1),
                ra_m=7.1e6, rp_altitude_m=550_000.0, i_deg=53.0,
                aop_deg=0.0, raan_deg=10.0, ta_deg=15.0,
                spacecraft=TV.SpacecraftConfig(
                    bus_dims=(1.0, 1.0, 1.0), panel_dims=(0.1, 0.2, 0.3),
                    bus_mass_kg=500.0, panel_mass_each_kg=0.0,
                    panel_offset_y_m=0.5, prop_mass_kg=10.0, id=1),
                gravity_model=:inverse_squared, EI_km=300.0,
                state_anchors_enabled=anchored,
                state_anchor_elapsed_s=[t_apo],
                state_anchor_states_j2000_m=[(1.0e7, 0.0, 0.0, 0.0, 3000.0, 0.0)],
            )
        end
        SM = SpaceAGORA.SimulationModel
        root = SM.Link(root=true, m=500.0, ref_area=12.0)
        ic = SM.InitialCondition(ra=planet.Rp_e + 550_000.0, rp=planet.Rp_e + 550_000.0, i=53.0, ω=0.0, Ω=10.0, ν=15.0)
        spacecraft = SM.SpacecraftModel(SM.Joint[], [root], root, true, 500.0, 0.0, root.inertia, 0, 0, ic, 1)
        args = TV.make_example_config(
            planet=planet, spacecraft=spacecraft, mission_time=600.0,
            initial_time=SpaceAGORA.SimulationModel.InitialTime(year=2020, month=1, day=1),
            dynamic_effectors=(SpaceAGORA.SimulationModel.InverseSquaredGravityModel(),),
            ephemerides_model=SpaceAGORA.SimulationModel.SimpleEphemeridesModel(),
            results=false, verbose=false, results_directory=dir)
        df = _frame(STATES, DT)
        for (anchored, expected) in ((true, 1), (false, 0))
            rows, _ = TV._orbit_rows_errors(scenario(anchored), args, df, n)
            @test rows[2].n_excluded_discontinuity == expected
        end
    end
end

end
