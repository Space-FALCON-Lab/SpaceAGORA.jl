"""Venus Express against ORVM (no Julia here; see amendment 1) (logs/vex_orvm_reference_preregistration_2026-10-10.md): scores, timing, position,
per-pass drag. Run from this directory after the runs are in runs/<manifest>/ and reference/ is built.
Needs scripts/orvm_at_times.jl (Julia, SPICE) for the position comparison."""
import os, sys, json, numpy as np, pandas as pd

H = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))  # work dir holding runs/, reference/ and fig8_digitized.csv
R_V, MU = 6051.8, 3.24858599e5  # km, km^3/s^2 (SpaceAGORA Venus)
RUNS = {'O-G115': 'vex_orvm_g115', 'O-Gfit': 'vex_orvm_gfit', 'O-F': 'vex_orvm_f', 'V-G': 'vex_orvm_vg', 'V-Gfit': 'vex_orvm_vgfit'}
ref = pd.read_csv(f'{H}/reference/orvm_apsides.csv')
RP = ref[ref.kind == 'peri'].set_index('index'); RA = ref[ref.kind == 'apo'].set_index('index')


def extract(t, X):
    """Copy of SpaceAGORA _extract_extrema_series (vacuum altitude, linear interpolation at the r.v sign change,
    500 s minimum separation, keep the lower periapsis / higher apoapsis within it)."""
    r = np.linalg.norm(X[:, :3], axis=1); alt = (r - R_V * 1e3) * 1e-3
    rd = np.einsum('ij,ij->i', X[:, :3], X[:, 3:]) / r
    P, A = [], []
    for i in range(len(t) - 1):
        s0, s1 = rd[i], rd[i + 1]
        if not (np.isfinite(s0) and np.isfinite(s1)): continue
        d = abs(s0) + abs(s1); w = 0.5 if d == 0 else abs(s0) / d
        te = (1 - w) * t[i] + w * t[i + 1]; ae = (1 - w) * alt[i] + w * alt[i + 1]
        for L, cond, better in ((P, s0 < 0 <= s1, lambda a, b: a < b), (A, s0 > 0 >= s1, lambda a, b: a > b)):
            if not cond: continue
            if not L or te - L[-1][0] >= 500: L.append([te, ae, t[i + 1] - t[i]])
            elif better(ae, L[-1][1]): L[-1] = [te, ae, t[i + 1] - t[i]]
    return np.array(P), np.array(A)


def energy(X):  # m, m/s -> km^2/s^2
    return 0.5 * np.sum((X[:, 3:] * 1e-3) ** 2, axis=1) - MU / (np.linalg.norm(X[:, :3], axis=1) * 1e-3)


def metrics(e, tele):
    e = np.asarray(e); return dict(mae=np.mean(abs(e)), rmse=np.sqrt(np.mean(e ** 2)), max_abs=np.max(abs(e)), nmae=np.mean(abs(e)) / (tele.max() - tele.min()), bias_mean=np.mean(e))


rows, timing, drag_sim, pos = [], [], {}, []
for lab, run in RUNS.items():
    d = f'{H}/runs/{run}'
    if not os.path.exists(f'{d}/telemetry_orbit_accuracy_summary.csv'): print('missing', run); continue
    S = pd.read_csv(f'{d}/telemetry_orbit_accuracy_summary.csv').set_index('event')
    E = pd.read_csv(f'{d}/telemetry_orbit_accuracy_errors.csv')
    row = dict(run=lab, manifest=run, cr=S.loc['apo', 'calibrated_cr'], apo_bias=S.loc['apo', 'calibrated_bias_km'], peri_bias=S.loc['peri', 'calibrated_bias_km'],
               n_peri=S.loc['peri', 'n_telemetry'], n_apo=S.loc['apo', 'n_telemetry'],
               apo_mae=S.loc['apo', 'mae_km'], apo_rmse=S.loc['apo', 'rmse_km'], apo_nmae_pct=100 * S.loc['apo', 'nmae'],
               decay_median=S.loc['apo', 'drag_decay_ratio_median'], decay_total=S.loc['apo', 'drag_decay_ratio_total'],
               peri_mae=S.loc['peri', 'mae_km'], peri_rmse=S.loc['peri', 'rmse_km'], peri_max=S.loc['peri', 'max_abs_km'])
    for ev in ('peri', 'apo'):
        e = E[E.event == ev]; m = metrics(e.sim_raw_interp_value_km - e.telemetry_value_km, e.telemetry_value_km.values)
        row.update({f'{ev}_raw_{k}': v for k, v in m.items()})
    row['apo_raw_nmae_pct'] = 100 * row.pop('apo_raw_nmae'); row['peri_raw_nmae_pct'] = 100 * row.pop('peri_raw_nmae')
    # state history: events, timing, sampling, per-pass drag
    st = pd.read_csv(f'{d}/states.csv.gz')
    t = st.time.values; X = st[[c for c in st.columns if c != 'time']].values
    P, A = extract(t, X)
    for ev, Z, Rf, off in (('peri', P, RP, 0), ('apo', A, RA, 1)):
        e = E[E.event == ev].sort_values('idx'); n = len(e)
        # the scorer's sim value at point idx is event idx - 1 (pass-aligned, no skip): check the copy reproduces it
        row[f'{ev}_extractor_check_max_km'] = float(np.max(abs(Z[:n, 1] - e.sim_raw_interp_value_km.values)))
        dt = Z[:n, 0] - Rf.loc[np.arange(n) + off, 't_since_epoch_s'].values
        timing.append(dict(run=lab, event=ev, n=n, mean_s=dt.mean(), first_s=dt[0], last_s=dt[-1], max_abs_s=np.max(abs(dt)), bracket_dt_median_s=np.median(Z[:n, 2]), bracket_dt_max_s=np.max(Z[:n, 2])))
    rows.append(row)
    Ept = energy(X); spd = np.linalg.norm(X[:, 3:], axis=1) * 1e-3
    dd = []
    for k, (tp, ap, _) in enumerate(P):
        i0 = np.argmin(abs(t - (tp - 1800))); i1 = np.argmin(abs(t - (tp + 1800))); ip = np.argmin(abs(t - tp))
        dd.append(dict(k=k, alt_km=ap, dv_mps=-1000 * (Ept[i1] - Ept[i0]) / spd[ip], gap0_s=t[i0] - (tp - 1800), gap1_s=t[i1] - (tp + 1800)))
    drag_sim[lab] = pd.DataFrame(dd); drag_sim[lab].to_csv(f'{H}/perpass_drag_sim_{run}.csv', index=False, float_format='%.9g')
    if run.startswith('vex_orvm_v'):
        # ORVM states at the output times, computed on sf3 by scripts/orvm_at_times.jl (amendment 1: no Julia on this workstation)
        O = pd.read_csv(f'{d}/pos_orvm.csv.gz')
        assert np.allclose(O.t_s.values, t, atol=1e-5)
        dr = np.linalg.norm(X[:, :3] * 1e-3 - O[['x_km', 'y_km', 'z_km']].values, axis=1)
        span = t <= RP.loc[54, 't_since_epoch_s'] + 60
        ilast = np.argmin(abs(t - P[54, 0]))
        pos.append(dict(run=lab, rms_km=np.sqrt(np.mean(dr[span] ** 2)), max_km=dr[span].max(), at_last_compared_periapsis_km=dr[ilast],
                        at_first_periapsis_km=dr[np.argmin(abs(t - P[0, 0]))], at_day10_km=dr[np.argmin(abs(t - 10 * 86400))], at_day30_km=dr[np.argmin(abs(t - 30 * 86400))]))
        pd.DataFrame(dict(t_s=t, dr_km=dr)).iloc[::10].to_csv(f'{H}/position_error_{run}.csv', index=False, float_format='%.6f')

R = pd.DataFrame(rows); R.to_csv(f'{H}/orvm_scores_full_precision.csv', index=False, float_format='%.17g')
T = pd.DataFrame(timing); T.to_csv(f'{H}/orvm_timing.csv', index=False, float_format='%.6f')
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 40)
print(R[['run', 'cr', 'apo_mae', 'apo_rmse', 'apo_nmae_pct', 'decay_median', 'decay_total', 'peri_mae', 'peri_rmse', 'peri_max', 'apo_bias', 'peri_bias']].to_string())
print(R[['run', 'apo_raw_mae', 'apo_raw_rmse', 'apo_raw_nmae_pct', 'apo_raw_bias_mean', 'peri_raw_mae', 'peri_raw_rmse', 'peri_raw_max_abs', 'peri_raw_bias_mean', 'peri_extractor_check_max_km', 'apo_extractor_check_max_km']].to_string())
print(T.to_string())
if pos: P_ = pd.DataFrame(pos); P_.to_csv(f'{H}/orvm_position_error.csv', index=False, float_format='%.6f'); print(P_.to_string())

# ---- per-pass drag: ORVM against Fig. 8 and the simulations ----
od = pd.read_csv(f'{H}/reference/orvm_perpass_drag.csv').set_index('k')
f8 = pd.read_csv(f'{H}/fig8_digitized.csv').set_index('rev')  # copy of vex_flight_density_20261008/digitized/fig8_digitized.csv
# Mapping A, as the step-2'' profile is keyed: rev 2951 -> pass 0, rev L >= 2952 -> pass L - 2950.
mapA = {2951: 0, **{L: L - 2950 for L in range(2952, 3006)}}
# Mapping B, from the ORVM count: Fig. 8 skips ORVM pass 1 and plots pass 16 twice (revs 2966 and 2967), so rev L >= 2967
# is pass L - 2951. Checked below by the altitude residual under each mapping.
mapB = {L: (k if L <= 2966 else L - 2951) for L, k in mapA.items()}
cmp = []
for L in mapA:
    cmp.append(dict(rev=L, fig8_alt_km=f8.loc[L, 'altitude_km'], fig8_dv_mps=f8.loc[L, 'drag_dv_mps'], passA=mapA[L], orvm_alt_A=od.loc[mapA[L], 'alt_km'], orvm_dv_A=od.loc[mapA[L], 'drag_dv_mps'],
                    passB=mapB[L], orvm_alt_B=od.loc[mapB[L], 'alt_km'], orvm_dv_B=od.loc[mapB[L], 'drag_dv_mps']))
C = pd.DataFrame(cmp)
for lab, dd in drag_sim.items():
    s = dd.set_index('k').dv_mps; C[f'sim_{lab}_A'] = [s.get(k, np.nan) for k in C.passA]
C.to_csv(f'{H}/perpass_drag_comparison.csv', index=False, float_format='%.9g')
res = C[C.fig8_dv_mps >= 0.0078]
summ = {}
for m in 'AB':
    r = res[f'orvm_dv_{m}'] / res.fig8_dv_mps
    summ[m] = dict(n=len(r), median=r.median(), q25=r.quantile(.25), q75=r.quantile(.75), min=r.min(), max=r.max(),
                   corr=np.corrcoef(res[f'orvm_dv_{m}'], res.fig8_dv_mps)[0, 1], orvm_total=res[f'orvm_dv_{m}'].sum(), fig8_total=res.fig8_dv_mps.sum())
for m in 'AB':
    rr = C.fig8_alt_km - C[f'orvm_alt_{m}']
    summ[f'alt_resid_{m}'] = dict(median=rr.median(), rms_about_median=float(np.sqrt(np.mean((rr - rr.median()) ** 2))), max_abs_about_median=float((rr - rr.median()).abs().max()))
summ['n_revs_where_A_differs_from_B'] = int((C.passA != C.passB).sum())
summ['first_rev_where_A_differs'] = int(C[C.passA != C.passB].rev.min()) if (C.passA != C.passB).any() else None
summ['orvm_total_passes_0_54'] = float(od.loc[0:54, 'drag_dv_mps'].sum())
summ['fig8_total_2951_3005'] = float(f8.loc[2951:3005, 'drag_dv_mps'].sum())
summ['orvm_noise_floor_passes_alt_gt_300km'] = dict(median=float(od[od.alt_km > 300].drag_dv_mps.median()), max=float(od[od.alt_km > 300].drag_dv_mps.abs().max()))
for lab, dd in drag_sim.items():
    s = dd.set_index('k').dv_mps
    rr = od.loc[0:54, 'drag_dv_mps']; ss = s.reindex(range(55))
    summ[f'sim_{lab}_vs_orvm_same_pass'] = dict(median_ratio=float((ss / rr).median()), total_sim=float(ss.sum()), total_orvm=float(rr.sum()))
json.dump(summ, open(f'{H}/perpass_drag_summary.json', 'w'), indent=1, default=float)
print(json.dumps(summ, indent=1, default=float))
