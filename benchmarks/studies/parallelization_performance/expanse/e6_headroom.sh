#!/usr/bin/env bash
# Expanse job E6h: why E6's 4096-spacecraft vacuum row is slower and noisier at 128 threads
# than at 64 on a two-socket EPYC 7742 node (job 56567768: timed medians 2.83 s at 128 and
# 1.66 s at 64, solves 2.00-14.79 s at 128). The hypothesis is that -t 128 leaves no core
# spare, so OS and runtime threads preempt inner-loop workers and a barrier waits for them.
#
# (a) Headroom: every process runs -t 128, with the inner width capped by
#     SPACEAGORA_INNER_THREAD_BUDGET at each of WIDTHS, interleaved over ROUNDS. If 112-124
#     are steady and no slower than 64 while 128 stays noisy, spare cores are the cause.
# (b) Each solve records the process's voluntary and involuntary context switches
#     (e6_headroom_point.jl), so preemption shows directly against the slow solves.
# Every round also runs the E6 64-thread point (-t 64, width 64) as the baseline on this node.
# (c) NUMA=1 adds that point bound to socket 0 (numactl --cpunodebind=0 --membind=0) in
#     each round. Off by default.
#
#   EXPANSE_ACCOUNT=<account> ./expanse.sh run --bench --cpus 128 --mem 200G --time 00:40:00 \
#       -- bash benchmarks/studies/parallelization_performance/expanse/e6_headroom.sh
#   DRY=1 bash .../e6_headroom.sh
#
# Uses the environment setup_env.sh built for E6 (ENV_DIR). Sizing (ASSUMED from E6 job
# 56567768's 128-thread solves: warm-up 9.1-10.3 s, timed 2.0-14.8 s): one process is about
# 10 s compile + 10 s warm-up + 3 x 3 s = ~30 s, up to ~60 s with the 14.8 s tail; 4 widths
# x 3 rounds plus the 64-thread baseline = 15 processes, 8-15 min; NUMA=1 adds 3 more, ~2-3 min.
set -u
cd "$(dirname "$0")/../../../.." || exit 1
DRY="${DRY:-0}"
JOB="${SLURM_JOB_ID:-local}"
OUT="${OUT:-$PWD/results/e6_headroom/${JOB}}"
CASE="${CASE:-gravity_4096sat_l50_vacuum_5800s}"
THREADS="${THREADS:-128}"
BASE_THREADS="${BASE_THREADS:-64}"
WIDTHS="${WIDTHS:-128 124 120 112}"
ROUNDS="${ROUNDS:-3}"
WARMUP="${WARMUP:-1}"; TIMED="${TIMED:-3}"
NUMA="${NUMA:-0}"
P=benchmarks/studies/parallelization_performance/expanse
ENV_DIR="${ENV_DIR:-data/mars_study_env}"
CSV_OUT="$OUT/e6_headroom.csv"

export SPACEAGORA_GRAM_WIND_MODE=nominal OPENBLAS_NUM_THREADS=1 SPACEAGORA_SAVE_BUNDLE=0
say() { echo "[e6h $(date -Iseconds)] $*"; }
run() { say "+ $*"; [ "$DRY" = 1 ] && return 0; "$@"; }
FAILS=0
point() {   # point <arm> <threads> <inner width> [launcher prefix...]
  local arm=$1 t=$2 w=$3; shift 3
  SPACEAGORA_CORE_BUDGET="$t" SPACEAGORA_INNER_THREAD_BUDGET="$w" \
  SPACEAGORA_RHS_CALIBRATION_PATH="$OUT/calib_${arm}_r${r}.toml" \
    run "$@" julia --startup-file=no --project="$ENV_DIR" -t "$t" "$P/e6_headroom_point.jl" --case="$CASE" \
      --arm="$arm" --solves=$((WARMUP + TIMED)) --warmup="$WARMUP" --out="$CSV_OUT"
  local rc=$?
  [ "$rc" = 0 ] || { say "FAILED rc=$rc arm=$arm round=$r"; FAILS=$((FAILS + 1)); }
}

say "job=$JOB host=$(hostname) commit=${GIT_COMMIT:-$(git rev-parse --short HEAD 2>/dev/null || echo unknown)} profile=${E6_PROFILE:-full} case=$CASE threads=$THREADS base=$BASE_THREADS widths=[$WIDTHS] rounds=$ROUNDS warmup=$WARMUP timed=$TIMED numa=$NUMA env=$ENV_DIR"
mkdir -p "$OUT"
[ "$DRY" = 1 ] || lscpu | grep -E "^(Model name|Socket|NUMA node[0-9]* CPU|Thread|Core)" > "$OUT/lscpu.txt"
for r in $(seq 1 "$ROUNDS"); do
  for w in $WIDTHS; do point "inner$w" "$THREADS" "$w"; done
  point "t${BASE_THREADS}" "$BASE_THREADS" "$BASE_THREADS"
  [ "$NUMA" = 1 ] && point "t${BASE_THREADS}_socket0" "$BASE_THREADS" "$BASE_THREADS" numactl --cpunodebind=0 --membind=0
done
say "done; $FAILS failed points; rows in $CSV_OUT"
[ "$FAILS" = 0 ]
