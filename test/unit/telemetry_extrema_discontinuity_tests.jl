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
function _states(nrows, dt; burn=nothing)
    a, e = 8.0e6, 0.4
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

@testset "extrema across a state replacement" begin
    dt = 60.0
    states = _states(1800, dt)
    clean = TV._extract_extrema_series(_frame(states, dt), PLANET, :vacuum)
    @test length(clean.apo.altitude) >= 3
    @test all(isfinite, clean.apo.altitude) && all(isfinite, clean.peri.altitude)

    # The simulation lags flight by 10 rows: at the last row before the first
    # apoapsis the simulation is still climbing, the flight state that replaces
    # it is already past apoapsis.
    rdot(s) = dot(s[1], s[2])
    k = findfirst(i -> rdot(states[i]) > 0 && rdot(states[i + 11]) < 0, 1:(length(states) - 11))
    @test k !== nothing
    replaced = vcat(states[1:k], states[(k + 11):end])
    jumped = TV._extract_extrema_series(_frame(replaced, dt), PLANET, :vacuum)
    nan_apo = findall(isnan, jumped.apo.altitude)
    @test length(nan_apo) == 1
    @test isnan(jumped.apo.speed_kmps[nan_apo[1]]) && isnan(jumped.apo.time_s[nan_apo[1]])
    @test count(isfinite, jumped.apo.altitude) == length(jumped.apo.altitude) - 1
    @test all(isfinite, jumped.peri.altitude)
    @test length(jumped.apo.altitude) == length(clean.apo.altitude)
    @test length(jumped.peri.altitude) == length(clean.peri.altitude)
end

@testset "ordinary propagation never reads as a discontinuity" begin
    for dt in (60.0, 600.0)
        # impulsive 2 m/s burn at row 90, shortly past the first apoapsis for dt=60
        nrows = dt == 60.0 ? 1800 : 180
        burn = (dt == 60.0 ? 90 : 9, 2.0)
        series = TV._extract_extrema_series(_frame(_states(nrows, dt; burn=burn), dt), PLANET, :vacuum)
        @test all(isfinite, series.apo.altitude) && all(isfinite, series.peri.altitude)
        @test all(isfinite, series.apo.speed_kmps) && all(isfinite, series.peri.speed_kmps)
    end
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

end
