#!/usr/bin/env bash
# Expanse job E5: the shipped policy against each fixed plan at 128 cores. PART picks one
# of three comparisons, so they can run as separate jobs:
#   mars      the 1024-spacecraft Mars solve (128+896, 1200 s) at 128 threads with each
#             RHS plan forced (forced_rhs.jl); the policy arm is E1b's 128-thread data.
#   vac4096   the 4096-spacecraft vacuum case through the E6 harness at budget 128 with
#             each forced RHS plan (rhs_* modes); the policy arm is E6's 128 point.
#   campaign  the Mars Monte Carlo on 512 samples at 128 cores: 16x8 and 8x16 process
#             pools, the threads route, and the policy's own choice (auto); 32x4 is E2's
#             strong_32x4. A split that fails is logged as "does not fit" with its exit code.
# Every arm runs REPS fresh processes; final-state hashes are on in every driver.
#
#   EXPANSE_ACCOUNT=<account> ./expanse.sh run --bench --time <T> -- \
#       "PART=mars bash benchmarks/studies/mars_mixed_regime_constellation/expanse/policy_vs_fixed.sh"
#   DRY=1 PART=mars bash .../policy_vs_fixed.sh
set -u
cd "$(dirname "$0")/../../../.." || exit 1
DRY="${DRY:-0}"
JOB="${SLURM_JOB_ID:-local}"
PART="${PART:?PART must be mars, vac4096 or campaign}"
REPS="${REPS:-5}"
OUT="$PWD/results/mars_policy_vs_fixed/${JOB}_${PART}"
B=benchmarks/studies/mars_mixed_regime_constellation
P=benchmarks/studies/parallelization_performance/expanse

ENV_DIR=data/mars_study_env   # built by setup_env.sh; under data/ so expanse.sh sync never prunes it
export SPACEAGORA_MARS_SATELLITE_SPK="${SPACEAGORA_MARS_SATELLITE_SPK:-$HOME/naif_kernels/mar099s.bsp}"
export SPACEAGORA_GRAM_PROCESS_POOL=off SPACEAGORA_GRAM_WIND_MODE=nominal OPENBLAS_NUM_THREADS=1 JULIA_WORKER_TIMEOUT=600
say() { echo "[mars_e5 $(date -Iseconds)] $*"; }
run() { say "+ $*"; [ "$DRY" = 1 ] && return 0; "$@"; }
jl() { julia --startup-file=no --project="$ENV_DIR" "$@"; }

say "job=$JOB host=$(hostname) commit=${GIT_COMMIT:-unknown} part=$PART reps=$REPS"
mkdir -p "$OUT"
FAILS=0
case "$PART" in
  mars)
    for r in $(seq 1 "$REPS"); do
      for m in serial satellite_batch per_satellite_effector_reduce flat_constellation_effector_queue; do
        SPACEAGORA_RHS_CALIBRATION_PATH="$OUT/calib_${m}_p$r.toml" run jl -t 128 $B/forced_rhs.jl --rhs-mode="$m" \
            --n-aero=128 --n-vac=896 --arc-s=1200 --sample=0 --repeats=1 --outdir="$OUT/$m" || FAILS=$((FAILS + 1))
      done
    done ;;
  vac4096)
    export SPACEAGORA_SAVE_BUNDLE=0
    for r in $(seq 1 "$REPS"); do
      for m in rhs_serial rhs_satellite rhs_per_satellite rhs_flat; do
        SPACEAGORA_CORE_BUDGET=128 SPACEAGORA_RHS_CALIBRATION_PATH="$OUT/calib_${m}_p$r.toml" \
          run jl -t 128 $P/e6_point.jl --case=gravity_4096sat_l50_vacuum_5800s --mode="$m" \
            --solves=4 --warmup=1 --process="$r" --out="$OUT/e5_vac4096.csv" || FAILS=$((FAILS + 1))
      done
    done ;;
  campaign)
    export SPACEAGORA_GRAM_LOCK_SCOPE=model
    arm() {   # arm <label> <driver threads> <run_campaign.jl options...>
      local label=$1 t=$2; shift 2
      run jl -t "$t" $B/run_campaign.jl --samples=1:512 --orbits=1 --mode=constellation --outdir="$OUT/${label}_p$r" "$@"
      local rc=$?
      [ "$rc" = 0 ] || { say "does not fit: $label process=$r rc=$rc"; FAILS=$((FAILS + 1)); }
      local strays; strays=$(ps -u "$(id -un)" -o pid=,comm=,args= | awk '$2 == "julia" && / --worker/ {print $1}')
      [ "$DRY" != 1 ] && [ -n "$strays" ] && { say "stray workers after $label: $strays"; kill $strays; }
    }
    for r in $(seq 1 "$REPS"); do
      arm 16x8 1 --workers=16 --worker-threads=8
      arm 8x16 1 --workers=8 --worker-threads=16
      arm threads 128 --route=threads
      arm auto 128
    done ;;
  *) say "unknown PART=$PART"; exit 2 ;;
esac
say "done; $FAILS failed runs"
[ "$FAILS" = 0 ]
