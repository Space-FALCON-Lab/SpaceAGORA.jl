#!/usr/bin/env bash
# Expanse job E1b (optional): process-to-process spread of the thread sweep's high counts.
# FRESH new processes at each of POINTS threads, one timed solve each (after the usual
# warm-ups), same 128 + 896 case and 1200 s arc as thread_sweep.sh. Run inside julia_job.slurm:
#
#   EXPANSE_ACCOUNT=<account> ./expanse.sh run --bench --cpus 128 --mem 200G --time 02:30:00 \
#       -- bash benchmarks/studies/mars_mixed_regime_constellation/expanse/thread_sweep_fresh.sh
#   DRY=1 bash .../thread_sweep_fresh.sh
#
# Sizing: trx50 32 + 992 at 1200 s took 258.65-389.20 s at 32-128 threads (log 2026-12-15);
# 15 processes at <= 389.20 s plus ~3 min of warm-ups each is ~2.4 h (ASSUMED margin).
set -u
cd "$(dirname "$0")/../../../.." || exit 1
DRY="${DRY:-0}"
JOB="${SLURM_JOB_ID:-local}"
OUT="$PWD/results/mars_threads_fresh/${JOB}"
N_AERO="${N_AERO:-128}"; N_VAC="${N_VAC:-896}"
ARC_S="${ARC_S:-1200}"
POINTS="${POINTS:-32 64 128}"
FRESH="${FRESH:-5}"
S=benchmarks/studies/mars_mixed_regime_constellation/thread_scaling.jl

ENV_DIR=data/mars_study_env   # built by setup_env.sh; under data/ so expanse.sh sync never prunes it
export SPACEAGORA_MARS_SATELLITE_SPK="${SPACEAGORA_MARS_SATELLITE_SPK:-$HOME/naif_kernels/mar099s.bsp}"
export SPACEAGORA_GRAM_PROCESS_POOL=off SPACEAGORA_GRAM_WIND_MODE=nominal OPENBLAS_NUM_THREADS=1
say() { echo "[mars_threads_fresh $(date -Iseconds)] $*"; }
run() { say "+ $*"; [ "$DRY" = 1 ] && return 0; "$@"; }

say "job=$JOB host=$(hostname) commit=${GIT_COMMIT:-unknown} case=${N_AERO}+${N_VAC} arc=$ARC_S points=[$POINTS] fresh=$FRESH"
mkdir -p "$OUT"
for f in $(seq 1 "$FRESH"); do
  for t in $POINTS; do
    export SPACEAGORA_RHS_CALIBRATION_PATH="$OUT/calib_t${t}_p${f}.toml"
    run julia --startup-file=no --project="$ENV_DIR" -t "$t" "$S" --n-aero="$N_AERO" --n-vac="$N_VAC" \
        --arc-s="$ARC_S" --sample=0 --repeats=1 --outdir="$OUT"
  done
done
say "done"
