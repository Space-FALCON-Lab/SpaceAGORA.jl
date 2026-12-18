#!/usr/bin/env bash
# Expanse job 2: thread sweep of one shared solve of the 128 + 896 mixed-regime Mars
# constellation, 1 to 128 threads on one node, so every point is comparable. One process
# per thread count; repeats run in that process after the first timed solve, only at the
# high counts. Run inside julia_job.slurm:
#
#   EXPANSE_ACCOUNT=<account> ./expanse.sh run --bench --cpus 128 --mem 200G --time 03:00:00 \
#       -- bash benchmarks/studies/mars_mixed_regime_constellation/expanse/thread_sweep.sh
#   DRY=1 bash .../thread_sweep.sh
#
# Extras: the accepted-step series (t, dt) of one extra untimed solve is written at the point
# STEPS_AT (default 128) to $OUT/steps_t<STEPS_AT>.csv. PROFILE=1 adds one profiled solve
# at 16 and at 128 threads (profile_t<N>.txt in $OUT), off by default.
#
# Sizing (each number's source is logs/2026-12-15_mars-mixed-regime-constellation.md):
# 128 + 896 over 300 s took 243.12 s forced serial and 160.17 s auto at 8 threads
# (sf3, mmc-diag128b), so serial at 1200 s is ~972 s (derived, 4 x 243.12). trx50 32 + 992
# at 1200 s (pre-#664 build) took 258.65-389.20 s at 16-128 threads. Upper bound: the four
# points <= 8 threads at the serial time, 16 once and 32/64/128 twice at 389.20 s, plus
# ~3 min of warm-ups per point: ~2.4 h. --time 03:00:00 (ASSUMED margin). PROFILE=1 adds
# one more solve at 16 and at 128 threads, at most 2 x 389.20 s = ~13 min (ASSUMED: the
# profiler's sampling overhead is not measured); it fits the same --time. The step
# series costs one more untimed solve at STEPS_AT (at most 389.20 s, ASSUMED: the longest
# measured solve).
set -u
cd "$(dirname "$0")/../../../.." || exit 1
DRY="${DRY:-0}"
JOB="${SLURM_JOB_ID:-local}"
OUT="$PWD/results/mars_threads/${JOB}"
N_AERO="${N_AERO:-128}"; N_VAC="${N_VAC:-896}"
ARC_S="${ARC_S:-1200}"
POINTS="${POINTS:-1 2 4 8 16 32 64 128}"
HIGH_FROM="${HIGH_FROM:-32}"
HIGH_REPEATS="${HIGH_REPEATS:-2}"
STEPS_AT="${STEPS_AT:-128}"
PROFILE="${PROFILE:-0}"
PROFILE_AT="${PROFILE_AT:-16 128}"
S=benchmarks/studies/mars_mixed_regime_constellation/thread_scaling.jl

ENV_DIR=data/mars_study_env   # built by setup_env.sh; under data/ so expanse.sh sync never prunes it
export SPACEAGORA_MARS_SATELLITE_SPK="${SPACEAGORA_MARS_SATELLITE_SPK:-$HOME/naif_kernels/mar099s.bsp}"
export SPACEAGORA_GRAM_PROCESS_POOL=off SPACEAGORA_GRAM_WIND_MODE=nominal OPENBLAS_NUM_THREADS=1
say() { echo "[mars_threads $(date -Iseconds)] $*"; }
run() { say "+ $*"; [ "$DRY" = 1 ] && return 0; "$@"; }

say "job=$JOB host=$(hostname) commit=${GIT_COMMIT:-unknown} case=${N_AERO}+${N_VAC} arc=$ARC_S points=[$POINTS] high_from=$HIGH_FROM high_repeats=$HIGH_REPEATS steps_at=$STEPS_AT profile=$PROFILE"
mkdir -p "$OUT"
for t in $POINTS; do
  reps=1; [ "$t" -ge "$HIGH_FROM" ] && reps=$HIGH_REPEATS
  export SPACEAGORA_RHS_CALIBRATION_PATH="$OUT/calib_t${t}.toml"
  extra=()
  [ "$t" = "$STEPS_AT" ] && extra+=(--save-steps="$OUT/steps_t${t}.csv")
  [ "$PROFILE" = 1 ] && [[ " $PROFILE_AT " == *" $t "* ]] && extra+=(--profile="$OUT/profile_t${t}.txt")
  run julia --startup-file=no --project="$ENV_DIR" -t "$t" "$S" --n-aero="$N_AERO" --n-vac="$N_VAC" \
      --arc-s="$ARC_S" --sample=0 --repeats="$reps" --outdir="$OUT" ${extra[@]+"${extra[@]}"}
done
say "done"
