#!/usr/bin/env bash
# Expanse job E6g: separate the causes of E6's 128-thread slowdown on the 4096-spacecraft
# vacuum row. E6h (job 56573957) left 2 free cores no better than none (medians 2.649 s
# at width 124, 2.880 s at 128, 1.753 s at -t 64), but every timed solve with no collection
# in it was fast (1.277 and 1.386 s at width 120, 1.555 and 1.962 s at 112) while solves with
# one were 2.1-3.3 s at the wide widths against 1.6-1.8 s at 64, with similar gc_s (0.3-0.5 s).
# So the cost looks tied to collections at high thread counts, beyond the collection itself.
#
# Arms, all on e6_headroom_point.jl, interleaved over ROUNDS:
#   t128        -t 128, width 128 (E6's point)
#   t128_gc1    -t 128, width 128, --gcthreads=1 (Julia defaults to one mark thread per thread)
#   t128_gcoff  -t 128, width 128, collector off during each solve (E6_GC_OFF=1)
#   t64         -t 64 (E6's 64-thread point, the baseline)
#   t64_gcoff   -t 64, collector off during each solve
# If t128_gcoff is fast and steady, collections are the cause; t128_gc1 then says whether
# the mark threads are. If t128_gcoff is still slow, it is the width itself (headroom, NUMA).
#
#   EXPANSE_ACCOUNT=<account> ./expanse.sh run --bench --cpus 128 --mem 200G --time 00:45:00 \
#       -- bash benchmarks/studies/parallelization_performance/expanse/e6_gc.sh
#   DRY=1 bash .../e6_gc.sh
#
# Before the first point the job waits up to LOAD_WAIT_S for the 1-minute load average to
# fall below LOAD_MAX: E6 and E6h both started with load1 at 15.6-15.7 from the node's
# previous tenant (logged by julia_job.slurm's gate, which does not gate on load).
# Sizing (ASSUMED from E6h: ~35 s per process, warm-up ~10 s): 5 arms x 4 rounds = 20
# processes, ~12 min, plus up to 5 min of load wait.
set -u
cd "$(dirname "$0")/../../../.." || exit 1
DRY="${DRY:-0}"
JOB="${SLURM_JOB_ID:-local}"
OUT="${OUT:-$PWD/results/e6_gc/${JOB}}"
CASE="${CASE:-gravity_4096sat_l50_vacuum_5800s}"
HI="${HI:-128}"; LO="${LO:-64}"
ROUNDS="${ROUNDS:-4}"
WARMUP="${WARMUP:-1}"; TIMED="${TIMED:-3}"
LOAD_MAX="${LOAD_MAX:-2}"; LOAD_WAIT_S="${LOAD_WAIT_S:-300}"
P=benchmarks/studies/parallelization_performance/expanse
ENV_DIR="${ENV_DIR:-data/mars_study_env}"
CSV_OUT="$OUT/e6_gc.csv"

export SPACEAGORA_GRAM_WIND_MODE=nominal OPENBLAS_NUM_THREADS=1 SPACEAGORA_SAVE_BUNDLE=0
say() { echo "[e6g $(date -Iseconds)] $*"; }
run() { say "+ $*"; [ "$DRY" = 1 ] && return 0; "$@"; }
FAILS=0
point() {   # point <arm> <threads> <gc off 0|1> [extra julia flags...]
  local arm=$1 t=$2 gcoff=$3; shift 3
  E6_GC_OFF="$gcoff" SPACEAGORA_CORE_BUDGET="$t" SPACEAGORA_INNER_THREAD_BUDGET="$t" \
  SPACEAGORA_RHS_CALIBRATION_PATH="$OUT/calib_${arm}_r${r}.toml" \
    run julia --startup-file=no --project="$ENV_DIR" -t "$t" "$@" "$P/e6_headroom_point.jl" --case="$CASE" \
      --arm="$arm" --solves=$((WARMUP + TIMED)) --warmup="$WARMUP" --out="$CSV_OUT"
  local rc=$?
  [ "$rc" = 0 ] || { say "FAILED rc=$rc arm=$arm round=$r"; FAILS=$((FAILS + 1)); }
}

say "job=$JOB host=$(hostname) commit=${GIT_COMMIT:-$(git rev-parse --short HEAD 2>/dev/null || echo unknown)} profile=${E6_PROFILE:-full} case=$CASE hi=$HI lo=$LO rounds=$ROUNDS warmup=$WARMUP timed=$TIMED env=$ENV_DIR"
mkdir -p "$OUT"
if [ "$DRY" != 1 ]; then
  lscpu | grep -E "^(Model name|Socket|NUMA node[0-9]* CPU|Thread|Core)" > "$OUT/lscpu.txt"
  t0=$SECONDS
  while awk -v m="$LOAD_MAX" '{ exit !($1 >= m) }' /proc/loadavg && (( SECONDS - t0 < LOAD_WAIT_S )); do sleep 15; done
  say "load at start: $(cat /proc/loadavg) after $((SECONDS - t0)) s of waiting"
fi
for r in $(seq 1 "$ROUNDS"); do
  point "t${HI}" "$HI" 0
  point "t${HI}_gc1" "$HI" 0 --gcthreads=1
  point "t${HI}_gcoff" "$HI" 1
  point "t${LO}" "$LO" 0
  point "t${LO}_gcoff" "$LO" 1
done
say "done; $FAILS failed points; rows in $CSV_OUT"
[ "$FAILS" = 0 ]
