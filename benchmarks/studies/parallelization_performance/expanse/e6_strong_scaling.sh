#!/usr/bin/env bash
# Expanse job E6: strong scaling of the 4096-spacecraft L50 vacuum row
# (gravity_4096sat_l50_vacuum_5800s) under the shipped default policy, for the paper's
# strong-scaling figure. One node, budgets 1 to 128 in powers of two, each point in fresh
# processes: one process per budget below HIGH_FROM, PROCS_HIGH from HIGH_FROM up. Each
# process runs WARMUP untimed-for-the-figure solves then TIMED solves, and every solve
# records its wall time and a hash of the final state (e6_point.jl). Then 1024 and 256
# spacecraft over the same 5800 s, and the primary spacecraft (member 1 of every ladder
# constellation) alone, at budget 128 and at budget 1. Run inside julia_job.slurm:
#
#   EXPANSE_ACCOUNT=<account> ./expanse.sh run --bench --cpus 128 --mem 200G --time 01:30:00 \
#       -- bash benchmarks/studies/parallelization_performance/expanse/e6_strong_scaling.sh
#   DRY=1 bash .../e6_strong_scaling.sh          # print the commands only
#   E6_PROFILE=test bash .../e6_strong_scaling.sh  # 10 s arcs: a correctness run, not a timing
#
# Budget = Julia threads (-t) and SPACEAGORA_CORE_BUDGET, so the policy sees the same
# number the process has. Each process gets its own calibration file, so no point reuses
# another's verdict, and a process at a budget never reads one written at another budget.
#
# Sizing (ASSUMED from the 2026-12-10 planA table in scripts/remote/expanse/paper_suite_planA.sh,
# measured on an older build, so an upper bound): this row took 106.6 s serial and 16.6 s to
# 24.3 s at 32 threads per solve. With WARMUP=1 TIMED=2 below HIGH_FROM and WARMUP=1
# TIMED=3 above, that is ~320 s serial, ~160 s at 2, ~80 s at 4, ~40 s at 8, ~25 s at 16,
# ~60 s at 16, and 5 x 4 x ~20 s = ~400 s at each of 32/64/128: ~1900 s of solves, plus
# startup and first-solve compile per process, 20-60 s (ASSUMED) x 24 processes: about
# 0.65-0.95 node-hours. --time 01:30:00 is margin.
set -u
cd "$(dirname "$0")/../../../.." || exit 1
DRY="${DRY:-0}"
JOB="${SLURM_JOB_ID:-local}"
OUT="${OUT:-$PWD/results/e6_strong_scaling/${JOB}}"
CASE="${CASE:-gravity_4096sat_l50_vacuum_5800s}"
SIDE_CASES="${SIDE_CASES:-gravity_1024sat_l50_vacuum_5800s gravity_256sat_l50_vacuum_5800s}"
PRIMARY="${PRIMARY:-gravity_1sat_l50_vacuum_5800s}"
POINTS="${POINTS:-1 2 4 8 16 32 64 128}"
SIDE_AT="${SIDE_AT:-128}"
HIGH_FROM="${HIGH_FROM:-32}"
PROCS_HIGH="${PROCS_HIGH:-5}"
WARMUP="${WARMUP:-1}"; TIMED_LOW="${TIMED_LOW:-2}"; TIMED_HIGH="${TIMED_HIGH:-3}"
MODE="${MODE:-policy}"
P=benchmarks/studies/parallelization_performance/expanse
ENV_DIR="${ENV_DIR:-data/mars_study_env}"   # built by the Mars study setup_env.sh (same pins); under data/ so expanse.sh sync never prunes it
CSV_OUT="$OUT/e6_solves.csv"

export SPACEAGORA_GRAM_WIND_MODE=nominal OPENBLAS_NUM_THREADS=1 SPACEAGORA_SAVE_BUNDLE=0
say() { echo "[e6 $(date -Iseconds)] $*"; }
run() { say "+ $*"; [ "$DRY" = 1 ] && return 0; "$@"; }
point() {   # point <case> <budget> <process index> <timed solves>
  local case=$1 t=$2 k=$3 timed=$4
  SPACEAGORA_CORE_BUDGET="$t" SPACEAGORA_RHS_CALIBRATION_PATH="$OUT/calib_${case}_t${t}_p${k}.toml" \
    run julia --startup-file=no --project="$ENV_DIR" -t "$t" "$P/e6_point.jl" --case="$case" --mode="$MODE" \
      --solves=$((WARMUP + timed)) --warmup="$WARMUP" --process="$k" --out="$CSV_OUT"
  local rc=$?
  [ "$rc" = 0 ] || { say "FAILED rc=$rc case=$case budget=$t process=$k"; FAILS=$((FAILS + 1)); }
}

say "job=$JOB host=$(hostname) commit=${GIT_COMMIT:-$(git rev-parse --short HEAD 2>/dev/null || echo unknown)} profile=${E6_PROFILE:-full} mode=$MODE case=$CASE points=[$POINTS] high_from=$HIGH_FROM procs_high=$PROCS_HIGH warmup=$WARMUP timed=$TIMED_LOW/$TIMED_HIGH side=[$SIDE_CASES]@$SIDE_AT primary=$PRIMARY"
mkdir -p "$OUT"
FAILS=0
for t in $POINTS; do
  if [ "$t" -ge "$HIGH_FROM" ]; then
    for k in $(seq 1 "$PROCS_HIGH"); do point "$CASE" "$t" "$k" "$TIMED_HIGH"; done
  else
    point "$CASE" "$t" 1 "$TIMED_LOW"
  fi
done
for c in $SIDE_CASES; do point "$c" "$SIDE_AT" 1 "$TIMED_HIGH"; done
point "$PRIMARY" "$SIDE_AT" 1 "$TIMED_HIGH"
point "$PRIMARY" 1 1 "$TIMED_HIGH"
say "done; $FAILS failed points; rows in $CSV_OUT"
[ "$FAILS" = 0 ]
