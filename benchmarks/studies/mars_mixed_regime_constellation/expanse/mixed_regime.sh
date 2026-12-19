#!/usr/bin/env bash
# Expanse job 3: mixed-regime main result. Each 64-spacecraft-or-fewer layout flies its
# full arc (one orbit plus the aerobrakers' phase spread) as one shared solve at 16
# threads and as separate solves (one per spacecraft) on a process pool, REPS fresh
# processes per mode. Share axis: 1, 8, 32 aerobrakers of 64 (the rest vacuum). Phased
# axis: 4, 16, 64 aerobrakers, no vacuum. Both modes save every spacecraft's final position
# and velocity (shared_*/final_rep<r>.csv, separate_*/rep<r>/final_states.csv). Run inside julia_job.slurm:
#
#   EXPANSE_ACCOUNT=<account> ./expanse.sh run --bench --cpus 128 --mem 200G --time 06:00:00 \
#       -- bash benchmarks/studies/mars_mixed_regime_constellation/expanse/mixed_regime.sh
#   DRY=1 bash .../mixed_regime.sh
#
# Sizing (trx50 pilot 2026-12-17, 64:0, full arc 16392.08 s, log 2026-12-15_mars-mixed-
# regime-constellation.md): shared solve at 16 threads 433.52 s (warm-up 88.05 s), its process
# ~550 s without the step series (derived); the 64 separate solves took 434.36 s summed, at
# most 25.11 s each. Upper bound, every layout as costly as 64:0: 18 shared processes x 550 s
# plus 18 separate runs x ~300 s (pool start and warm-up, ASSUMED) is ~4.3 h; --time 06:00:00.
# A layout with fewer than 8 spacecraft (4:0) gets a 1-worker pool cap, which the router does
# not use: its separate solves run on the coordinator and run_campaign.jl exits 1 after writing
# its CSV; the loop carries on.
set -u
cd "$(dirname "$0")/../../../.." || exit 1
DRY="${DRY:-0}"
JOB="${SLURM_JOB_ID:-local}"
OUT="$PWD/results/mars_mixed_regime/${JOB}"
LAYOUTS="${LAYOUTS:-1:63 8:56 32:32 4:0 16:0 64:0}"   # n_aero:n_vac
REPS="${REPS:-3}"
SHARED_THREADS="${SHARED_THREADS:-16}"
WORKERS="${WORKERS:-16}"; WORKER_THREADS="${WORKER_THREADS:-4}"
B=benchmarks/studies/mars_mixed_regime_constellation

ENV_DIR=data/mars_study_env   # built by setup_env.sh; under data/ so expanse.sh sync never prunes it
export SPACEAGORA_MARS_SATELLITE_SPK="${SPACEAGORA_MARS_SATELLITE_SPK:-$HOME/naif_kernels/mar099s.bsp}"
export MARS_STUDY_DENSITY_PERTURBATION=off   # shared and separate draw the same density; see scenario.jl
export SPACEAGORA_GRAM_PROCESS_POOL=off SPACEAGORA_GRAM_WIND_MODE=nominal SPACEAGORA_GRAM_LOCK_SCOPE=model OPENBLAS_NUM_THREADS=1
export JULIA_WORKER_TIMEOUT=600
say() { echo "[mars_mixed $(date -Iseconds)] $*"; }
run() { say "+ $*"; [ "$DRY" = 1 ] && return 0; "$@"; }
jl() { julia --startup-file=no --project="$ENV_DIR" "$@"; }

say "job=$JOB host=$(hostname) commit=${GIT_COMMIT:-unknown} layouts=[$LAYOUTS] reps=$REPS shared_threads=$SHARED_THREADS pool=${WORKERS}x${WORKER_THREADS}"
mkdir -p "$OUT"
for layout in $LAYOUTS; do
  a=${layout%:*}; v=${layout#*:}
  for r in $(seq 1 "$REPS"); do
    run jl -t "$SHARED_THREADS" $B/thread_scaling.jl --n-aero="$a" --n-vac="$v" --arc-s=full \
        --save-final="$OUT/shared_${a}_${v}/final_rep$r.csv" --outdir="$OUT/shared_${a}_${v}"
    run jl -t 1 $B/run_campaign.jl --n-aero="$a" --n-vac="$v" --mode=separate --samples=0:0 \
        --workers="$WORKERS" --worker-threads="$WORKER_THREADS" --outdir="$OUT/separate_${a}_${v}/rep$r"
  done
done
strays=$(ps -u "$(id -un)" -o pid=,comm=,args= | awk '$2 == "julia" && / --worker/ {print $1}')
if [ "$DRY" != 1 ] && [ -n "$strays" ]; then say "stray workers after the drivers ended: $strays"; kill $strays; fi
say "done"
