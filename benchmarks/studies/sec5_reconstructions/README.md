# Sec. V aerobraking reconstructions

Reproduces the aerobraking reconstructions of the JAIS 2026 paper (Mars Odyssey with the Tolson density and with
MarsGRAM, Venus Express against ESA's ORVM_T19 orbit) on this SpaceAGORA.jl tree, through the exported
`SpaceAGORA.TelemetryVerification.run_verification` / `VerificationRequest`. It does not need the
SpaceAGORAMissionReconstructions (MRR) repository. Final numbers are taken on a frozen commit; set
`SPACEAGORA_RUN_COMMIT` to that commit if the tree is not a git checkout.

Run everything from the tree root. Every Julia job on a lab machine goes through the memory cap and the agent lock:

```bash
J="systemd-run --user --scope -p MemoryMax=16G -p MemorySwapMax=0 -q -- julia --startup-file=no --project=. -t 1"
```

## Files

| Path | What |
|---|---|
| `run_reconstructions.jl` | `--runs=a,b --profile=full\|quick --outdir=<dir>`; one `run_verification` per manifest |
| `manifests/odyssey_tolson.toml`, `odyssey_marsgram.toml` | MRR `main` 2c8948d, verbatim plus a header (`odyssey_tolson.toml` also sets the optional key `stop_on_entry = true`, which ends a draw that loses its orbit below EI; default false). `odyssey_marsgram.toml` must stay identical, below its header, to `../odyssey_verified_campaign/odyssey_marsgram.toml` |
| `manifests/vex_orvm_{g115,f,gfit,vg}.toml` | MRR unpublished branch `recon/vex-deb` 5be7c1f, verbatim plus a header; `vex_orvm_f` has one path rewrite (its header says which) |
| `manifests/odyssey_marsgram_anchored.toml` | `odyssey_marsgram.toml` with the 25 NAV state anchors of `odyssey_tolson_passkeyed_anchored.toml` appended, so MarsGRAM is scored on the same anchored footing as the pass-keyed Tolson run |
| `manifests/vex_V5pd_pubel.toml` | `vex_V5pd.toml` without the ORVM initial state, so the run starts from the ESA-published elements: the sensitivity of the VenusGRAM case to the initial periapsis |
| `manifests/vex_final/step2pp_orvmkey.csv` | measured per-pass drag profile read by `vex_orvm_f` (MRR unpublished branch `recon/vex-deb`, same path under `manifests/`) |
| `vex_orvm_reference/build_reference.jl` | builds the ORVM reference feathers from the NAIF kernel |
| `post/rescore_replication.jl`, `post/ensemble_stats.py` | Odyssey rescoring against the regenerated reference, and nine-draw statistics |
| `post/analyze_orvm.py`, `post/orvm_at_times.jl`, `post/fig8_digitized.csv` | VEX scoring, timing and per-pass drag analysis. `fig8_digitized.csv` holds the per-pass periapsis altitude and drag $\Delta V$ digitized from Fig. 8 of Damiani et al., "Flight Dynamics Operations for Venus Express Aerobraking Campaign", 25th ISSFD, Munich, 2015 |

All six manifests have PLM maneuver orbits `[6, 36, 41, 45]` for VEX (checked) and the 31-burn list for Odyssey.
`vex_orvm_g115` is the paper's "VenusGRAM" column, `vex_orvm_f` its "measured-drag" column. `vex_orvm_gfit` and
`vex_orvm_vg` are the other ORVM variants; they are not in the paper's summary table.

## Inputs that are not in the repository

* Odyssey: the two `*_kernel.feather` apsis files and the accelerometer-density feather are tracked under `data/telemetry/Odyssey/`.
* Odyssey regenerated reference (the paper's scoring reference since 2026-10-06): the two files
  `True_Odyssey_{periapsis,apoapsis}_alts_kernel_scorerdef.feather` live in the paper repository,
  `data/raw/odyssey_reference_rescore_20261004/`. They are not copied here; pass the directory to `rescore_replication.jl`.
* MarsGRAM and VenusGRAM runs need GRAMSuite.jl at `data/GRAMSuite.jl` (a symlink to a checkout of `dev-GRAMSuite.jl` works) and its data.
* Venus Express reference (ESA ORVM_T19). Download, do not commit:
  `ORVM_T19___________00001.BSP` from
  <https://naif.jpl.nasa.gov/pub/naif/pds/data/vex-e_v-spice-6-v2.0/vexsp_2000/DATA/SPK/>
  (MRR's README names this location). Check
  `sha256sum ORVM_T19___________00001.BSP` starts with `6b422c694f96bd33` (full
  `6b422c694f96bd33c2104de04433c2853e2aacd3d07205f10c6ac490ab512dc9`; the builder aborts on a mismatch). Then, with `naif0012.tls` from NAIF
  (<https://naif.jpl.nasa.gov/pub/naif/generic_kernels/lsk/>):

  ```bash
  $J benchmarks/studies/sec5_reconstructions/vex_orvm_reference/build_reference.jl --selfcheck
  $J benchmarks/studies/sec5_reconstructions/vex_orvm_reference/build_reference.jl <ORVM.BSP> <refdir> <naif0012.tls>
  mkdir -p data/telemetry/VEx/orvm && cp <refdir>/vex_orvm_{periapsis,apoapsis}.feather data/telemetry/VEx/orvm/
  ```

  `*.feather` is gitignored, so the copies stay out of commits. `<refdir>/orvm_apsides.csv` and the other CSVs are inputs to `post/analyze_orvm.py`.

## Commands per paper product

Environment: the runner sets `SPACEAGORA_GRAM_WIND_MODE=nominal` unless it is already set. It prints and records
`SPACEAGORA_TELEMETRY_TOLERANCE_SCALE` (see below) in `<outdir>/<run>/run_meta.toml` with the commit, host, wall time,
every `SPACEAGORA_TELEMETRY_*` variable that is set, the scale (1.0 when unset) and the effective tolerances. The exported result exposes only
`dt_max_orbit_s`; the rel/abs orbit and atmosphere tolerances and `dt_max_atm_s` are recorded as "not exposed", so a rerun relies on the scale and
the env values to reproduce them.

```bash
OUT=<outdir>
# Odyssey, Tolson density (tab:aerobraking_summary column 1, tab:verification_summary)
$J benchmarks/studies/sec5_reconstructions/run_reconstructions.jl --runs=odyssey_tolson --profile=full --outdir=$OUT
# Odyssey, MarsGRAM (column 2)
$J benchmarks/studies/sec5_reconstructions/run_reconstructions.jl --runs=odyssey_marsgram --profile=full --outdir=$OUT
# Venus Express, VenusGRAM (column 4) and measured drag (column 3)
$J benchmarks/studies/sec5_reconstructions/run_reconstructions.jl --runs=vex_orvm_g115,vex_orvm_f --profile=full --outdir=$OUT
```

### Nine-draw Odyssey tolerance sweep

The paper's Tolson column is the median of nine runs that differ only in integration tolerance. They were run with the
tolerance multiplier 1 (unset), 0.999, 0.996, 0.997, 0.998, 1.001, 1.002, 1.003, 1.004 (record: sf3 and local
`main_71956cd11` progress logs, study variable `SPACEAGORA_EXP_TOL_SCALE`). This tree takes the multiplier from
`SPACEAGORA_TELEMETRY_TOLERANCE_SCALE`, added by a separate PR; the runner only passes it through and records it, and
this study does not implement scaling. Check that the PR is in the frozen commit before the sweep.

```bash
for s in 1.0 0.999 0.996 0.997 0.998 1.001 1.002 1.003 1.004; do
  SPACEAGORA_TELEMETRY_TOLERANCE_SCALE=$s $J benchmarks/studies/sec5_reconstructions/run_reconstructions.jl \
      --runs=odyssey_tolson --profile=full --outdir=$OUT/tol_$s
done
```

### Post-processing

```bash
# regenerated-reference rescoring (needs the scorerdef feathers, see above)
$J benchmarks/studies/sec5_reconstructions/post/rescore_replication.jl $OUT/rescore \
    benchmarks/studies/sec5_reconstructions/manifests/odyssey_tolson.toml <regenerated reference dir> \
    nom=$OUT/tol_1.0/odyssey_tolson t0999=$OUT/tol_0.999/odyssey_tolson ...
python3 benchmarks/studies/sec5_reconstructions/post/ensemble_stats.py $OUT/rescore/rescore_summary.csv \
    tolson=nom,t0999,...

# VEX: gather runs/<manifest>/{summary,errors,states.csv.gz} and reference/ in one work dir, then
mkdir -p $W/runs && cp -r $OUT/vex_orvm_* $W/runs/ && gzip -f $W/runs/*/states.csv
cp benchmarks/studies/sec5_reconstructions/post/fig8_digitized.csv $W/ && cp -r <refdir> $W/reference
python3 benchmarks/studies/sec5_reconstructions/post/analyze_orvm.py $W
```

`rescore_replication.jl` calls the scorer's internal `TelemetryVerification._`-functions (as the paper's rescore did), so it can
break when those change; it is post-processing, not part of the exported-API runs. `analyze_orvm.py`'s position comparison
needs `post/orvm_at_times.jl` run on the ORVM kernel (`julia --project=. post/orvm_at_times.jl <BSP> <naif0012.tls> in.csv out.csv`).

## Expected paper values (regression check)

Source: `main.tex` at paper `origin/main`, tab:aerobraking_summary and tab:verification_summary.

| Quantity | Tolson | MarsGRAM | VEX measured drag (`vex_orvm_f`) | VEX VenusGRAM (`vex_orvm_g115`) |
|---|---|---|---|---|
| Apoapsis MAE, km | 158.88 | 498.02 | 47.35 | 320.01 |
| Apoapsis RMS, km | 182.61 | 580.82 | 81.46 | 512.26 |
| Apoapsis nMAE, % | 0.652 (median of nine draws; range 0.636 to 1.165) | 2.043 | 1.31 | 8.84 |
| Drag-decay ratio | 0.922 | 0.807 | 0.943 | 1.350 |
| Periapsis MAE, km | 0.767 | 1.63 | 0.644 | 0.547 |
| Periapsis RMS, km | 1.17 | 2.33 | 0.707 | 0.599 |

Odyssey rows are scored against the regenerated reference (`post/rescore_replication.jl`); the runner's own summary scores
against the original kernel products, so its Odyssey numbers differ (e.g. median nMAE 0.642% original vs 0.652% regenerated).
Odyssey apoapsis counts: 273 compared apsides; VEX: 55 apoapsides. These are not bit-reproducible across platforms (apo
`max_abs` differs between arm64 and x86_64); compare MAE, nMAE and decay, not worst point.

## Notes for the full run

* GRAM loading uses `SpaceAGORA.RuntimeServices._prepare_gramsuite_load_path!`, the same call as `benchmarks/studies/odyssey_verified_campaign`
  (no exported equivalent). `vex_orvm_f` also needs GRAM, since its `gram_pass_exponential` atmosphere wraps a GRAM model. In a fresh worktree
  `data/GRAMSuite.jl` is an empty submodule directory; replace it with a symlink to a checkout of the dev GRAMSuite.jl (do not stage that change).
* Quick-profile smoke (2026-12-19, base a988542a4, 1 thread): `odyssey_tolson`, `odyssey_marsgram`, `vex_orvm_f` and `vex_orvm_g115` each ran 8 orbits in 25 to 40 s of simulation. Their values are not paper values.
