# Pilot of the mixed-regime Mars constellation: one orbit, sample 0, with the
# physical checks that decide whether the scenario is fit to campaign.
#
#   julia --project=<env with SpaceAGORA, SpaceAGORAEDG, CSV, DataFrames> \
#       benchmarks/studies/mars_mixed_regime_constellation/run_pilot.jl \
#       [--outdir=DIR] [--sample=0] [--orbits=1] [--smoke=SECONDS]
#
# --smoke=S flies only the eight-spacecraft constellation for S seconds and prints
# its basic health, for getting the scenario to construct and run.
# Wall times printed are rough indications, not performance measurements.
using SpaceAGORA
using SpaceAGORAEDG
using CSV
using DataFrames
using LinearAlgebra
import SPICE
using Printf
using Statistics

const REPO_ROOT = normpath(joinpath(@__DIR__, "..", "..", ".."))

# GRAMSuite must be imported at top level so its extension methods exist before the
# scenario calls them (see benchmarks/studies/parallelization_performance/cases.jl).
if !isdefined(SpaceAGORA, :GRAMSuite)
    SpaceAGORA.RuntimeServices._prepare_gramsuite_load_path!(joinpath(REPO_ROOT, "data", "GRAMSuite.jl"); prepend=true)
    @eval import GRAMSuite
end
SpaceAGORA.EDGServices.require_provider()

include(joinpath(@__DIR__, "scenario.jl"))
include(joinpath(@__DIR__, "metrics.jl"))
using .MarsMixedConstellation: build_scenario, build_example_reference, set_gram_environment!,
    GM_PHOBOS_M3S2, GM_DEIMOS_M3S2, INITIAL_TIME

const SETTLING_WINDOW_S = 300.0     # attitude statistics start here (ASSUMED)
# Wheel momentum capacity per axis in N m s (ASSUMED): my recollection of a
# Mars Odyssey-class wheel, not checked against a source in the repository.
const WHEEL_CAPACITY_NMS = 12.0

function parse_arguments(args)
    opts = Dict("outdir" => joinpath(REPO_ROOT, "output", "mars_mixed_regime_constellation"),
                "sample" => "0", "orbits" => "1", "smoke" => "")
    for a in args
        m = match(r"^--([a-z]+)=(.*)$", a)
        (m === nothing || !haskey(opts, m[1])) && error("Unknown argument $a")
        opts[m[1]] = m[2]
    end
    return opts
end

# ---- running ---------------------------------------------------------------

function run_case(label, (args, fields)::Tuple)
    wall = @elapsed sol = SpaceAGORA.run_simulation(args; save_fields=fields, return_solution=true, save_trajectory=false)
    csv = joinpath(args.simulation_settings.results_directory, "simulation_results.csv")
    df = CSV.read(csv, DataFrame)
    return (label=label, df=df, csv=csv, retcode=string(sol.retcode), wall_s=wall)
end

# ---- metrics (pass metrics are in metrics.jl) ---------------------------------

function attitude_metrics(df, k, ei_m)
    t = df.time
    err = rad2deg.(col(df, k, "attitude_error_rad"))
    settled = findall(>=(SETTLING_WINDOW_S), t)
    pass = findall(col(df, k, "altitude") .<= ei_m)
    h = norm.(eachrow(vec3(df, k, "wheel_h_nms")))
    τ = norm.(eachrow(vec3(df, k, "wheel_torque_nm")))
    return (err_max=maximum(err[settled]), err_rms=sqrt(mean(err[settled] .^ 2)),
        err_pass_max=isempty(pass) ? NaN : maximum(err[pass]), err_max_all=maximum(err),
        aero_max=maximum(norm.(eachrow(vec3(df, k, "aero_torque_nm")))), unload_impulse=col(df, k, "unload_impulse_nms")[end],
        aero_pass_max=isempty(pass) ? NaN : maximum(norm.(eachrow(vec3(df, k, "aero_torque_nm")[pass, :]))),
        tau_pass_max=isempty(pass) ? NaN : maximum(τ[pass]),
        h_max=maximum(h), h_axis_max=[maximum(abs, vec3(df, k, "wheel_h_nms")[:, j]) for j in 1:3], tau_max=maximum(τ))
end

# Commanded panel angle of attack against the incidence the aerodynamic model sees,
# during the pass (link 2; link 3 differs by the same amount, the panels being symmetric).
function incidence_metrics(df, k, ei_m)
    pass = findall(col(df, k, "altitude") .<= ei_m)
    isempty(pass) && return nothing
    cmd = col(df, k, "panel_alpha_rad_1")[pass]
    flow = col(df, k, "flow_incidence_rad_2")[pass]
    d = rad2deg.(flow .- cmd)
    root = rad2deg.(col(df, k, "flow_incidence_rad_1")[pass] .- pi / 2)
    β = rad2deg.(col(df, k, "flow_incidence_rad_4")[pass])
    wind = norm.(eachrow(vec3(df, k, "wind")[pass, :]))
    return (diff_mean=mean(d), diff_rms=sqrt(mean(d .^ 2)), diff_maxabs=maximum(abs, d),
        root_pitch_maxabs=maximum(abs, root), sideslip_maxabs=maximum(abs, β), wind_max=maximum(wind))
end

# ---- report ----------------------------------------------------------------

const REPORT = IOBuffer()
function say(args...)
    println(args...)
    println(REPORT, args...)
end
f(x; d=3) = isnan(x) ? "NaN" : Printf.format(Printf.Format("%.$(d)f"), x)

function report_run(run, info)
    say("  $(run.label): retcode=$(run.retcode), simulated time=$(f(run.df.time[end]; d=1)) s " *
        "($(nrow(run.df)) rows), wall=$(f(run.wall_s; d=0)) s (rough), file=$(run.csv)")
end

function report_constellation(run, info)
    ei_m, planet, df = info.ei_m, info.planet, run.df
    say("\n(b) Attitude hold, error to the LVLH target, after a $(SETTLING_WINDOW_S) s settling window; |h_wheels| over the whole run")
    for (j, k) in enumerate(info.members)
        m = attitude_metrics(df, j, ei_m)
        say(@sprintf("  sc %d (%s): max %.4f deg, RMS %.4f deg, max in pass %s deg, max incl. window %.4f deg; max|h| %.4f N m s (axes %s); max wheel torque %.3e N m; peak aero torque %.3e N m; unload impulse %.3f N m s; max|h| is %.1f %% of the assumed %.0f N m s capacity",
            k, info.aerobraker[j] ? "aerobraker" : "vacuum", m.err_max, m.err_rms, f(m.err_pass_max; d=4), m.err_max_all,
            m.h_max, join(map(x -> @sprintf("%.4f", x), m.h_axis_max), "/"), m.tau_max, m.aero_max, m.unload_impulse,
            100 * maximum(m.h_axis_max) / WHEEL_CAPACITY_NMS, WHEEL_CAPACITY_NMS))
    end
    say("\n(c) Aerobrakers (limits: heat rate $(info.limits.heat_rate) W/cm2, heat load $(info.limits.heat_load) J/cm2)")
    passes = Dict{Int, Any}()
    for (j, k) in enumerate(info.members)
        info.aerobraker[j] || continue
        m = pass_metrics(df, j, planet, ei_m)
        passes[k] = m
        say(@sprintf("  sc %d: min alt %.3f km at t=%.1f s (pass %.1f-%.1f s, %d segment(s)); heat rate max EDG-estimate %.4f / thermal-model %.4f W/cm2; heat load max EDG %.3f / thermal-model %.3f J/cm2",
            k, m.min_alt_m / 1e3, m.t_periapsis, m.pass_start, m.pass_end, m.segments,
            m.edg_heat_rate_max, m.heat_rate_max, m.edg_heat_load_max, m.heat_load_max))
        say(@sprintf("         engine per-link peaks: panels (links 2/3) heat rate %.4f/%.4f W/cm2, heat load %.3f/%.3f J/cm2; bus (link 1) heat rate %.4f W/cm2, heat load %.3f J/cm2; max over links of the stored per-link rate %.4f vs sc heat_rate field %.4f W/cm2",
            m.link_rate_max[2], m.link_rate_max[3], m.link_load_max[2], m.link_load_max[3], m.link_rate_max[1], m.link_load_max[1],
            maximum(m.link_rate_max), m.heat_rate_max))
        say(@sprintf("         panel alpha during pass: link2 %.2f..%.2f deg, link3 %.2f..%.2f deg; outside pass: link2 %.2f..%.2f deg, link3 %.2f..%.2f deg",
            m.alpha_pass[1]..., m.alpha_pass[2]..., m.alpha_out[1]..., m.alpha_out[2]...))
        say(@sprintf("         apoapsis to apoapsis (t=%.1f -> %.1f s%s): dE=%.2f J/kg, apoapsis radius %.3f -> %.3f km (%.3f km)",
            m.t_apo_before, m.t_apo_after, m.apoapsis_reached ? "" : ", NEXT APOAPSIS NOT REACHED", m.dE,
            m.ra_before / 1e3, m.ra_after / 1e3, m.dRa / 1e3))
        am = attitude_metrics(df, j, ei_m)
        say(@sprintf("         in pass: peak aerodynamic torque about the CoM %.3e N m, peak wheel torque %.3e N m",
            am.aero_pass_max, am.tau_pass_max))
        i = incidence_metrics(df, j, ei_m)
        i === nothing || say(@sprintf("         commanded vs aerodynamic-model incidence of link 2 in pass: mean %.3f deg, RMS %.3f deg, max |.| %.3f deg; root pitch from flow max %.3f deg, sideslip max %.3f deg; GRAM wind max %.1f m/s (not in the incidence)",
            i.diff_mean, i.diff_rms, i.diff_maxabs, i.root_pitch_maxabs, i.sideslip_maxabs, i.wind_max))
    end
    say("\n(d) Vacuum spacecraft")
    for (j, k) in enumerate(info.members)
        info.aerobraker[j] && continue
        m = pass_metrics(df, j, planet, ei_m)
        α = (col(df, j, "panel_alpha_rad_1"), col(df, j, "panel_alpha_rad_2"))
        say(@sprintf("  sc %d: min alt %.3f km (interface %.0f km); panel alpha range link2 %.6f deg, link3 %.6f deg (max-min, initial %.3f deg); dE across periapsis passage %.4f J/kg (apoapsis radius change %.4f km)%s",
            k, m.min_alt_m / 1e3, ei_m / 1e3, rad2deg(maximum(α[1]) - minimum(α[1])), rad2deg(maximum(α[2]) - minimum(α[2])),
            rad2deg(α[1][1]), m.dE, m.dRa / 1e3, m.apoapsis_reached ? "" : " (NEXT APOAPSIS NOT REACHED)"))
    end
    return passes
end

function report_shared_solve(full, solo, info)
    say("\n(e) Shared solve: aerobraker 1 in the 8-spacecraft run against aerobraker 1 alone (same state, same seed)")
    a = pass_metrics(full.df, 1, info.planet, info.ei_m)
    b = pass_metrics(solo.df, 1, info.planet, info.ei_m)
    say(@sprintf("  dE per pass: %.4f (8 sc) vs %.4f (alone) J/kg, difference %.4f J/kg (%.4f %% of the pass dE)", a.dE, b.dE, a.dE - b.dE, 100 * (a.dE - b.dE) / b.dE))
    say(@sprintf("  periapsis time: %.4f vs %.4f s, difference %.4f s; min altitude %.4f vs %.4f km",
        a.t_periapsis, b.t_periapsis, a.t_periapsis - b.t_periapsis, a.min_alt_m / 1e3, b.min_alt_m / 1e3))
    say(@sprintf("  apoapsis after: %.4f vs %.4f km; peak thermal-model heat rate %.4f vs %.4f W/cm2",
        a.ra_after / 1e3, b.ra_after / 1e3, a.heat_rate_max, b.heat_rate_max))
end

function report_example(full, ref, info)
    say("\n(f) Aerobraker 1 in the 6-DOF constellation against the Odyssey example's physics (3-DOF, J2, same orbit and atmosphere)")
    a = pass_metrics(full.df, 1, info.planet, info.ei_m)
    b = pass_metrics(ref.df, 1, info.planet, info.ei_m)
    say(@sprintf("  dE per pass: %.2f (6-DOF) vs %.2f (example physics) J/kg, difference %.2f J/kg (%.2f %%)", a.dE, b.dE, a.dE - b.dE, 100 * (a.dE - b.dE) / b.dE))
    say(@sprintf("  apoapsis radius change: %.3f vs %.3f km; periapsis time %.2f vs %.2f s; min altitude %.3f vs %.3f km",
        a.dRa / 1e3, b.dRa / 1e3, a.t_periapsis, b.t_periapsis, a.min_alt_m / 1e3, b.min_alt_m / 1e3))
    say(@sprintf("  peak heat rate, EDG estimate: %.4f vs %.4f W/cm2; thermal model: %.4f vs %.4f W/cm2 (limit %.2f)",
        a.edg_heat_rate_max, b.edg_heat_rate_max, a.heat_rate_max, b.heat_rate_max, info.limits.heat_rate))
    say(@sprintf("  peak heat load, EDG estimate: %.3f vs %.3f J/cm2; thermal model: %.3f vs %.3f J/cm2",
        a.edg_heat_load_max, b.edg_heat_load_max, a.heat_load_max, b.heat_load_max))
    say(@sprintf("  panel alpha during pass, link 2: %.2f..%.2f deg (6-DOF) vs %.2f..%.2f deg (example physics)",
        a.alpha_pass[1]..., b.alpha_pass[1]...))
end

# Peak acceleration of a moon on spacecraft k about the planet-centered frame, the
# form the engine's third-body model uses (direct term minus the planet's own), from
# the saved positions and the same SPICE kernel pool. Positions are J2000 inertial.
function moon_peak_acceleration(df, k, moon, μ, observer, et0)
    pos = vec3(df, k, "pos")
    peak = 0.0
    for (row, t) in enumerate(df.time)
        rb = SPICE.spkpos(moon, et0 + t, "J2000", "NONE", observer)[1] .* 1e3
        d = rb .- pos[row, :]
        peak = max(peak, norm(μ .* (d ./ norm(d)^3 .- rb ./ norm(rb)^3)))
    end
    return peak
end

function report_moons(df, info)
    et0 = ephemerides_epoch_seconds(SpiceEphemeridesModel(), INITIAL_TIME)
    say("\nThird-body moons: kernel load order (later answers overlapping segments first):")
    foreach(f -> say("  ", basename(f)), SpaceAGORA.SimulationModel.Planets._loaded_kernel_files())
    for k in (1, 5)
        j = findfirst(==(k), info.members)
        j === nothing && continue
        say(@sprintf("  sc %d peak third-body acceleration: Phobos %.3e m/s2, Deimos %.3e m/s2",
            k, moon_peak_acceleration(df, j, "PHOBOS", GM_PHOBOS_M3S2, "MARS BARYCENTER", et0),
            moon_peak_acceleration(df, j, "DEIMOS", GM_DEIMOS_M3S2, "MARS BARYCENTER", et0)))
    end
end

# Independence of the density perturbation between spacecraft: the perturbation factor
# (perturbed over mean density) of each pass's predicted track, from the run's
# perturbation log (kind 2 rows, one knot per pass_dt), against time from the pass's
# first knot, for every pair of aerobrakers' first passes.
function report_perturbation_independence(run, info)
    log = CSV.read(joinpath(dirname(run.csv), "gram_density_perturbation_log.csv"), DataFrame)
    track(sat) = (rows = log[(log.kind .== 2) .& (log.sat .== sat) .& (log.pass .== minimum(log.pass[(log.kind .== 2) .& (log.sat .== sat)])), :]; (rows.t_s .- rows.t_s[1], rows.r))
    say("\nDensity perturbation factor (perturbed/mean) of each aerobraker's first pass against time from entry (perturbation log, kind 2):")
    sats = [j for j in eachindex(info.members) if info.aerobraker[j]]
    for a in sats
        t, r = track(a)
        say(@sprintf("  sc %d: %d knots over %.0f s, factor range %.3f..%.3f", info.members[a], length(r), t[end], minimum(r), maximum(r)))
    end
    for (ia, a) in enumerate(sats), b in sats[ia + 1:end]
        ta, ra = track(a); tb, rb = track(b)
        n = min(length(ra), length(rb))
        say(@sprintf("  sc %d vs sc %d over the first %d knots: correlation %.3f, RMS difference of the factor %.3f, max |difference| %.3f",
            info.members[a], info.members[b], n, cor(ra[1:n], rb[1:n]), sqrt(mean((ra[1:n] .- rb[1:n]) .^ 2)), maximum(abs, ra[1:n] .- rb[1:n])))
    end
end

# ---- main ------------------------------------------------------------------

function main(opts)
    sample, orbits = parse(Int, opts["sample"]), parse(Float64, opts["orbits"])
    outdir = abspath(opts["outdir"])
    mkpath(outdir)
    set_gram_environment!()
    say("Mars mixed-regime constellation pilot, sample $sample, $orbits orbit(s); base commit and settings in the run log")
    smoke = isempty(opts["smoke"]) ? nothing : parse(Float64, opts["smoke"])

    args, fields, info = build_scenario(; sample_index=sample, n_orbits=orbits, mission_time_s=smoke,
        results_directory=joinpath(outdir, "constellation8"))
    say("(a) Runs ($(length(info.members)) spacecraft, arc $(f(info.mission_time_s; d=1)) s, orbit period of aerobraker 1 $(f(info.period_s; d=1)) s)")
    full = run_case("8-spacecraft constellation", (args, fields))
    report_run(full, info)
    if smoke !== nothing
        for (j, k) in enumerate(info.members)
            say(@sprintf("  smoke sc %d: min alt %.2f km, max attitude error %.5f deg, max |h| %.5f N m s, alpha_1 %.3f deg, mode %s",
                k, minimum(col(full.df, j, "altitude")) / 1e3, rad2deg(maximum(col(full.df, j, "attitude_error_rad"))),
                maximum(norm.(eachrow(vec3(full.df, j, "wheel_h_nms")))), rad2deg(col(full.df, j, "panel_alpha_rad_1")[end]),
                col(full.df, j, "edg_mode_code")[end]))
        end
        return nothing
    end

    solo_args, solo_fields, _ = build_scenario(; sample_index=sample, n_orbits=orbits, spacecraft=[1],
        results_directory=joinpath(outdir, "aerobraker1_only"))
    solo = run_case("aerobraker 1 alone", (solo_args, solo_fields))
    report_run(solo, info)
    ref = run_case("example physics, aerobraker 1", build_example_reference(; sample_index=sample,
        mission_time_s=info.mission_time_s, results_directory=joinpath(outdir, "example_physics_aerobraker1")))
    report_run(ref, info)

    report_constellation(full, info)
    report_moons(full.df, info)
    report_perturbation_independence(full, info)
    report_shared_solve(full, solo, info)
    report_example(full, ref, info)
    open(joinpath(outdir, "summary.txt"), "w") do io
        write(io, String(take!(REPORT)))
    end
    say("\nSummary written to $(joinpath(outdir, "summary.txt"))")
    return nothing
end

main(parse_arguments(ARGS))
