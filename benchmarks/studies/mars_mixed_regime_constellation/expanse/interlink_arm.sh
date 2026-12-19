#!/usr/bin/env bash
# Expanse job: the interlink arm of the mixed-regime study. 8 aerobrakers, each with a
# companion trailing it by 50 km (16 spacecraft), fly the full arc, REPS fresh processes
# per arm: one shared solve at 16 threads with the laser links on, one with them off, and
# the links-off spacecraft as separate solves on a WORKERSxWORKER_THREADS process pool.
# Both modes save their final states; compare_final_states.jl gives the links' effect on
# each spacecraft and the shared-versus-separate difference with the links off. Run inside julia_job.slurm:
#
#   EXPANSE_ACCOUNT=<account> ./expanse.sh run --bench --cpus 128 --mem 200G --time TIME_PLACEHOLDER \
#       -- bash benchmarks/studies/mars_mixed_regime_constellation/expanse/interlink_arm.sh
#   DRY=1 bash .../interlink_arm.sh
set -u
cd "$(dirname "$0")/../../../.." || exit 1
DRY="${DRY:-0}"
JOB="${SLURM_JOB_ID:-local}"
OUT="$PWD/results/mars_interlink_arm/${JOB}"
AERO="${AERO:-8}"; COMPANIONS="${COMPANIONS:-8}"
REPS="${REPS:-3}"
SHARED_THREADS="${SHARED_THREADS:-16}"
WORKERS="${WORKERS:-16}"; WORKER_THREADS="${WORKER_THREADS:-4}"
B=benchmarks/studies/mars_mixed_regime_constellation

ENV_DIR=data/mars_study_env   # built by setup_env.sh; under data/ so expanse.sh sync never prunes it
export SPACEAGORA_MARS_SATELLITE_SPK="${SPACEAGORA_MARS_SATELLITE_SPK:-$HOME/naif_kernels/mar099s.bsp}"
export MARS_STUDY_DENSITY_PERTURBATION=off   # shared and separate draw the same density; see scenario.jl
export SPACEAGORA_GRAM_PROCESS_POOL=off SPACEAGORA_GRAM_WIND_MODE=nominal SPACEAGORA_GRAM_LOCK_SCOPE=model OPENBLAS_NUM_THREADS=1
export JULIA_WORKER_TIMEOUT=600
say() { echo "[mars_interlink $(date -Iseconds)] $*"; }
run() { say "+ $*"; [ "$DRY" = 1 ] && return 0; "$@"; }
jl() { julia --startup-file=no --project="$ENV_DIR" "$@"; }

say "job=$JOB host=$(hostname) commit=${GIT_COMMIT:-unknown} aero=$AERO companions=$COMPANIONS reps=$REPS shared_threads=$SHARED_THREADS pool=${WORKERS}x${WORKER_THREADS}"
mkdir -p "$OUT"
for r in $(seq 1 "$REPS"); do
  for links in on off; do
    run jl -t "$SHARED_THREADS" $B/thread_scaling.jl --n-aero="$AERO" --n-vac=0 --companions="$COMPANIONS" \
        --links="$links" --arc-s=full --save-final="$OUT/links_${links}/rep$r/final.csv" --outdir="$OUT/links_${links}/rep$r"
  done
  run jl -t 1 $B/run_campaign.jl --n-aero="$AERO" --n-vac=0 --companions="$COMPANIONS" --links=off --mode=separate \
      --samples=0:0 --workers="$WORKERS" --worker-threads="$WORKER_THREADS" --outdir="$OUT/separate/rep$r"
done
say "links on vs off (the links' effect)"; run jl $B/compare_final_states.jl "$OUT/links_on/rep1/final.csv" "$OUT/links_off/rep1/final.csv"
say "links off: shared vs separate"; run jl $B/compare_final_states.jl "$OUT/links_off/rep1/final.csv" "$OUT/separate/rep1/final_states.csv"
strays=$(ps -u "$(id -un)" -o pid=,comm=,args= | awk '$2 == "julia" && / --worker/ {print $1}')
if [ "$DRY" != 1 ] && [ -n "$strays" ]; then say "stray workers after the drivers ended: $strays"; kill $strays; fi
say "done"
