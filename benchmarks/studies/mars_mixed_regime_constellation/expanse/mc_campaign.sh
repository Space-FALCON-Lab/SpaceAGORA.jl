#!/usr/bin/env bash
# Expanse job 1: GRAM Monte Carlo of the 8-spacecraft mixed-regime Mars constellation,
# one orbit per sample, through run_monte_carlo on a processes x threads pool
# (32 workers x 4 threads on a 128-core node by default). Run inside julia_job.slurm:
#
#   EXPANSE_ACCOUNT=<account> ./expanse.sh run --bench --cpus 128 --mem 200G --time 02:00:00 \
#       -- bash benchmarks/studies/mars_mixed_regime_constellation/expanse/mc_campaign.sh
#   DRY=1 bash .../mc_campaign.sh        # prints the commands, runs no Julia
#
# Sizing (trx50, 2026-12-17, 64 samples of 1 orbit, logs/2026-12-15_mars-mixed-regime-
# constellation.md): 16 x 4 took 91.7 s (with #681) and 93.9 s, peak 38.7 / 38.6 GB, mean
# sample 56.2 / 59.1 s. Derived for 32 x 4: ~77 GB (2 x 38.7); 2048 samples on 128 slots,
# 16 rounds of ~60 s, ~16 min plus worker start-up. --mem 200G and --time 02:00:00 leave
# margin for Expanse's slower cores and 128-way contention (ASSUMED).
#
# Strong scaling (STRONG=1 by default, STRONG=0 skips it): after the main run, samples
# 1:512 again at 4x4, 8x4, 16x4 and 32x4 (workers x worker threads) into
# $OUT/strong_<W>x<T>, then samples 1:16 serially (no workers, one thread) into
# $OUT/strong_serial. The block adds an estimated ~1.2 node-hours (ASSUMED), hence
# --time 02:00:00 above.
set -u
cd "$(dirname "$0")/../../../.." || exit 1
DRY="${DRY:-0}"
JOB="${SLURM_JOB_ID:-local}"
OUT="$PWD/results/mars_mc/${JOB}"
SAMPLES="${SAMPLES:-1:2048}"
WORKERS="${WORKERS:-32}"
WORKER_THREADS="${WORKER_THREADS:-4}"
STRONG="${STRONG:-1}"
STRONG_WORKERS="${STRONG_WORKERS:-4 8 16 32}"
R=benchmarks/studies/mars_mixed_regime_constellation/run_campaign.jl

ENV_DIR=data/mars_study_env   # built by setup_env.sh; under data/ so expanse.sh sync never prunes it
export SPACEAGORA_MARS_SATELLITE_SPK="${SPACEAGORA_MARS_SATELLITE_SPK:-$HOME/naif_kernels/mar099s.bsp}"
export SPACEAGORA_GRAM_WIND_MODE=nominal SPACEAGORA_GRAM_LOCK_SCOPE=model OPENBLAS_NUM_THREADS=1
export JULIA_WORKER_TIMEOUT=600
say() { echo "[mars_mc $(date -Iseconds)] $*"; }
run() { say "+ $*"; [ "$DRY" = 1 ] && return 0; "$@"; }

say "job=$JOB host=$(hostname) commit=${GIT_COMMIT:-unknown} workers=${WORKERS}x${WORKER_THREADS} samples=$SAMPLES strong=$STRONG"
mkdir -p "$OUT"
( while true; do echo "$(date +%T) $(free -g | awk '/Mem:/{print "used_GB="$3" avail_GB="$7}')"; sleep 60; done ) > "$OUT/mem.log" &
MEMLOG=$!
run julia --startup-file=no --project="$ENV_DIR" -t 1 "$R" --samples="$SAMPLES" --orbits=1 --mode=constellation \
    --workers="$WORKERS" --worker-threads="$WORKER_THREADS" --outdir="$OUT"
rc=$?
if [ "$rc" = 0 ] && [ "$STRONG" = 1 ]; then
  for w in $STRONG_WORKERS; do
    run julia --startup-file=no --project="$ENV_DIR" -t 1 "$R" --samples=1:512 --orbits=1 --mode=constellation \
        --workers="$w" --worker-threads=4 --outdir="$OUT/strong_${w}x4"
  done
  run julia --startup-file=no --project="$ENV_DIR" -t 1 "$R" --samples=1:16 --orbits=1 --mode=constellation \
      --workers=0 --outdir="$OUT/strong_serial"
fi
kill $MEMLOG 2>/dev/null
# run_campaign.jl shuts its pool down itself; this catches a worker left behind, by PID,
# only julia processes of this user started with --worker.
strays=$(ps -u "$(id -un)" -o pid=,comm=,args= | awk '$2 == "julia" && / --worker/ {print $1}')
if [ "$DRY" != 1 ] && [ -n "$strays" ]; then say "stray workers after the driver ended: $strays"; kill $strays; fi
say "done rc=$rc"
exit $rc
