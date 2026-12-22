# Rescore Odyssey runs of the 2026-10-11 record-replication study against (a) the original kernel
# apsis products (the record's reference, also what every runner summary uses) and (b) the
# regenerated scorer-definition products of 2026-10-04 (the paper's reference since 2026-10-06).
# No propagation. Same method as odyssey_170_regression_20261011/scripts/rescore_170.jl: the
# simulator's own scorer functions from main (TV._load_telemetry_curve, _compare_orbit_curve,
# _estimate_event_biases, _apo_decay_diagnostic), the manifest maneuver list and +-500 km cap,
# per-event alignment b = -median(e1..e10), mask_to_sim_span=true for partial arcs.
# Copied from the JAIS-2026-SpaceAGORA paper repository, data/raw/odyssey_original_replication_20261011/scripts/rescore_replication.jl.
# Changed: the manifest and the regenerated-reference directory are arguments (the paper's ones lived at fixed paths).
# usage: julia --project=. rescore_replication.jl <outdir> <manifest.toml> <regenerated reference dir> <tag>=<dir with telemetry_orbit_accuracy_{errors,summary}.csv> ...
# The regenerated dir holds True_Odyssey_{periapsis,apoapsis}_alts_kernel_scorerdef.feather (paper repo: data/raw/odyssey_reference_rescore_20261004).
using SpaceAGORA, CSV, DataFrames, Printf, Statistics
const TV = SpaceAGORA.TelemetryVerification
const ROOT = pkgdir(SpaceAGORA)
length(ARGS) >= 4 || error("usage: rescore_replication.jl <outdir> <manifest.toml> <regenerated reference dir> <tag>=<dir> ...")
OUT = ARGS[1]; mkpath(OUT)
const MANIFEST = abspath(ARGS[2])
const REGEN = abspath(ARGS[3])
refs = Dict(
    "original" => (peri=joinpath(ROOT, "data/telemetry/Odyssey/True_Odyssey_periapsis_alts_kernel.feather"),
                   apo=joinpath(ROOT, "data/telemetry/Odyssey/True_Odyssey_apoapsis_alts_kernel.feather")),
    "regenerated" => (peri=joinpath(REGEN, "True_Odyssey_periapsis_alts_kernel_scorerdef.feather"),
                      apo=joinpath(REGEN, "True_Odyssey_apoapsis_alts_kernel_scorerdef.feather")))
runs = [(split(a, "=")[1], split(a, "=")[2]) for a in ARGS[4:end]]
cfg = only(TV._load_scenarios_from_manifest(MANIFEST))
burns = Float64.(isempty(cfg.maneuver_orbit_numbers_campaign) ? cfg.maneuver_orbit_numbers : cfg.maneuver_orbit_numbers_campaign)
summary = DataFrame(); allerr = DataFrame(); maxrepro = 0.0
for (tag, dir) in runs
    stored = CSV.read(joinpath(dir, "telemetry_orbit_accuracy_errors.csv"), DataFrame)
    stored_sum = CSV.read(joinpath(dir, "telemetry_orbit_accuracy_summary.csv"), DataFrame)
    sim = Dict(ev => sort(stored[stored.event .== ev, :], :telemetry_axis) for ev in ("peri", "apo"))
    for ev in ("peri", "apo")
        @assert issubset(sim[ev].telemetry_axis, 19.0:sim[ev].telemetry_axis[end])
    end
    # A run leaves out an apsis detected across a state replacement; score on the full orbit axis with NaN
    # there, so the scorer excludes it instead of interpolating over the gap.
    full = Dict(ev => begin
            ax = collect(19.0:sim[ev].telemetry_axis[end]); v = fill(NaN, length(ax))
            v[Int.(sim[ev].telemetry_axis .- 18)] .= sim[ev].sim_raw_interp_value_km; (axis=ax, value=v)
        end for ev in ("peri", "apo"))
    for (refname, paths) in sort(collect(refs); by=first)
        tele = Dict(ev => TV._load_telemetry_curve(getproperty(paths, Symbol(ev)), cfg.compare_points_full) for ev in ("peri", "apo"))
        score(bias) = Dict(ev => TV._compare_orbit_curve("odyssey_tolson", ev, tele[ev].orbit, tele[ev].altitude,
                full[ev].value; sim_axis=full[ev].axis,
                bias=get(bias, ev, 0.0), mask_to_sim_span=true) for ev in ("peri", "apo"))
        raw = score(Dict{String,Float64}())
        bias = TV._estimate_event_biases([raw["peri"][2], raw["apo"][2]], cfg.calibration.bias_abs_max_km)
        fin = score(bias)
        dec = TV._apo_decay_diagnostic(tele["apo"].orbit, tele["apo"].altitude, full["apo"].axis,
                                       full["apo"].value .+ bias["apo"], burns)
        for ev in ("peri", "apo")
            s, e = fin[ev]
            push!(summary, (tag=tag, reference=refname, event=ev, n=nrow(e),
                axis_last=e.telemetry_axis[end], alignment_km=bias[ev],
                mae_km=s.mae_km, rmse_km=s.rmse_km, nmae_pct=100*s.nmae, max_abs_km=s.max_abs_km,
                drag_decay_ratio_median=ev == "apo" ? dec.drag_decay_ratio_median : NaN,
                drag_decay_ratio_total=ev == "apo" ? dec.drag_decay_ratio_total : NaN,
                drag_decay_n=ev == "apo" ? dec.drag_decay_n : 0))
            append!(allerr, hcat(DataFrame(tag=fill(tag, nrow(e)), reference=fill(refname, nrow(e))), e); cols=:union)
            if refname == "original" && hasproperty(stored_sum, :calibrated_bias_km)
                r = only(stored_sum[stored_sum.event .== ev, :])
                d = [s.mae_km - r.mae_km, s.rmse_km - r.rmse_km, s.nmae - r.nmae, bias[ev] - r.calibrated_bias_km,
                     maximum(abs.(e.error_km .- sim[ev].error_km))]
                global maxrepro = max(maxrepro, maximum(abs.(d)))
                @printf("%-22s %-4s runner-summary reproduction max|diff| = %.3g\n", tag, ev, maximum(abs.(d)))
            end
        end
    end
end
@printf("max reproduction difference over all runs: %.3g\n", maxrepro)
CSV.write(joinpath(OUT, "rescore_summary.csv"), summary)
CSV.write(joinpath(OUT, "rescore_errors.csv"), allerr)
println("== tag, reference: apo n MAE RMSE max nMAE% decay_median decay_total align | peri MAE RMSE max align")
for g in groupby(summary, [:tag, :reference]; sort=false)
    a = only(g[g.event .== "apo", :]); p = only(g[g.event .== "peri", :])
    println(rpad(a.tag, 20), " ", rpad(a.reference, 11), " ", a.n, " ", a.mae_km, " ", a.rmse_km, " ", a.max_abs_km, " ",
            a.nmae_pct, " ", a.drag_decay_ratio_median, " ", a.drag_decay_ratio_total, " ", a.alignment_km, " | ",
            p.mae_km, " ", p.rmse_km, " ", p.max_abs_km, " ", p.alignment_km)
end
