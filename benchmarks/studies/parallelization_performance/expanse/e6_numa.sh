#!/usr/bin/env bash
# Expanse job E6n: does spreading the 4096-spacecraft vacuum row across both sockets cost
# more than the extra cores give? E6 found 128 threads slower than 64 (2.83 s vs 1.66 s);
# E6g found collections the largest identifiable cost, with node-to-node spread as large as
# the effect. This job holds the thread count and moves the cores and the memory instead.
#
# Expanse exp nodes: 2 x EPYC 7742, NPS4. NUMA nodes 0-3 are socket 0 (cores 0-63),
# nodes 4-7 socket 1 (cores 64-127). Arms, interleaved over ROUNDS, on e6_headroom_point.jl:
#   t64            -t 64, no binding (the E6 point; the kernel places it)
#   t64_s0         -t 64 on socket 0, memory on socket 0 (cores 0-63, nodes 0-3)
#   t64_s0_remote  -t 64 on socket 0, memory on socket 1 (every access crosses the link)
#   t64_split      -t 64 as 32 + 32 (cores 0-31 and 64-95), memory local to each core
#   t65_span       -t 65 on cores 0-64: all of socket 0 plus core 64 on socket 1, local memory
#   t128           -t 128, whole node (the E6 point)
# t64_s0 vs t64_split isolates the cost of spanning sockets at equal width; t64_s0 vs
# t64_s0_remote bounds the cost of remote memory alone; t65_span differs from t64_s0 by one
# thread on the other socket, so it isolates the cost of the run spanning two sockets.
#
# Each process also records the node's /sys numastat counters before and after it
# (numa_hit, numa_miss, other_node summed over nodes) as a cheap remote-access measure;
# other processes on the node would add to them, and the job owns the whole node.
#
# Solves keep only their endpoints (E6_SAVE_TRAJECTORY, e6_headroom_point.jl), so collections
# from per-step trajectory storage do not mask the placement effect.
#
#   EXPANSE_ACCOUNT=<account> ./expanse.sh run --bench --cpus 128 --mem 200G --time 00:20:00 \
#       -- bash benchmarks/studies/parallelization_performance/expanse/e6_numa.sh
#   DRY=1 bash .../e6_numa.sh
#
# Sizing (ASSUMED from E6h, 15 processes in 537 s, ~36 s each): 6 arms x 2 rounds = 12
# processes, ~7 min, plus up to 2 min of load wait.
set -u
cd "$(dirname "$0")/../../../.." || exit 1
DRY="${DRY:-0}"
JOB="${SLURM_JOB_ID:-local}"
OUT="${OUT:-$PWD/results/e6_numa/${JOB}}"
CASE="${CASE:-gravity_4096sat_l50_vacuum_5800s}"
ROUNDS="${ROUNDS:-2}"
WARMUP="${WARMUP:-1}"; TIMED="${TIMED:-3}"
LOAD_MAX="${LOAD_MAX:-2}"; LOAD_WAIT_S="${LOAD_WAIT_S:-120}"
P=benchmarks/studies/parallelization_performance/expanse
ENV_DIR="${ENV_DIR:-data/mars_study_env}"
CSV_OUT="$OUT/e6_numa.csv"
NUMA_CSV="$OUT/e6_numa_counters.csv"
export SPACEAGORA_GRAM_WIND_MODE=nominal SPACEAGORA_GRAM_PROCESS_POOL=off OPENBLAS_NUM_THREADS=1 SPACEAGORA_SAVE_BUNDLE=0
say() { echo "[e6n $(date -Iseconds)] $*"; }
run() { say "+ $*"; [ "$DRY" = 1 ] && return 0; "$@"; }
numa_counts() {   # numa_hit numa_miss other_node, summed over the node's NUMA nodes
  awk '$1 == "numa_hit" { h += $2 } $1 == "numa_miss" { m += $2 } $1 == "other_node" { o += $2 }
       END { print h + 0, m + 0, o + 0 }' /sys/devices/system/node/node*/numastat 2>/dev/null || echo "NA NA NA"
}
FAILS=0
point() {   # point <arm> <threads> [launcher prefix...]
  local arm=$1 t=$2; shift 2
  local before after
  before=$(numa_counts)
  SPACEAGORA_CORE_BUDGET="$t" SPACEAGORA_INNER_THREAD_BUDGET="$t" \
  SPACEAGORA_RHS_CALIBRATION_PATH="$OUT/calib_${arm}_r${r}.toml" \
    run "$@" julia --startup-file=no --project="$ENV_DIR" -t "$t" "$P/e6_headroom_point.jl" --case="$CASE" \
      --arm="$arm" --solves=$((WARMUP + TIMED)) --warmup="$WARMUP" --out="$CSV_OUT"
  local rc=$?
  after=$(numa_counts)
  [ "$DRY" = 1 ] || echo "$arm,$r,$before,$after" | tr ' ' ',' >> "$NUMA_CSV"
  [ "$rc" = 0 ] || { say "FAILED rc=$rc arm=$arm round=$r"; FAILS=$((FAILS + 1)); }
}
say "job=$JOB host=$(hostname) commit=${GIT_COMMIT:-$(git rev-parse --short HEAD 2>/dev/null || echo unknown)} case=$CASE rounds=$ROUNDS warmup=$WARMUP timed=$TIMED env=$ENV_DIR save_trajectory=${E6_SAVE_TRAJECTORY:-0}"
mkdir -p "$OUT"
if [ "$DRY" != 1 ]; then
  command -v numactl > /dev/null || { say "numactl not found; the pinned arms cannot run"; exit 1; }
  lscpu | grep -E "^(Model name|Socket|NUMA node[0-9]* CPU|Thread|Core)" > "$OUT/lscpu.txt"
  numactl --hardware > "$OUT/numactl_hardware.txt"
  echo "arm,round,hit_before,miss_before,other_before,hit_after,miss_after,other_after" > "$NUMA_CSV"
  t0=$SECONDS
  while awk -v m="$LOAD_MAX" '{ exit !($1 >= m) }' /proc/loadavg && (( SECONDS - t0 < LOAD_WAIT_S )); do sleep 15; done
  say "load at start: $(cat /proc/loadavg) after $((SECONDS - t0)) s of waiting"
fi
for r in $(seq 1 "$ROUNDS"); do
  point t64 64
  point t64_s0 64 numactl --physcpubind=0-63 --membind=0-3
  point t64_s0_remote 64 numactl --physcpubind=0-63 --membind=4-7
  point t64_split 64 numactl --physcpubind=0-31,64-95 --localalloc
  point t65_span 65 numactl --physcpubind=0-64 --localalloc
  point t128 128
done
say "done; $FAILS failed points; rows in $CSV_OUT"
[ "$FAILS" = 0 ]
