#!/usr/bin/env bash
# Review 3, C59/C65: strong scaling to the whole 128-core node, for the 4096-spacecraft constellation and one
# campaign, through paper_suite_review3.sh (same env, replicates, digests and RSS columns).
#   constellation  row p1_4096sat (gravity_4096sat_l50_vacuum_5800s), modes predictive and rhs_satellite
#   campaign       row p4_mars32 (montecarlo_heavy_aerobraking) at CAMPAIGN_SAMPLES samples (default 128, so the
#                  pool can use every core), modes outer_process and predictive
#   serial         both rows once, mode serial, at budget 1 (the speedup denominator)
# Budgets: BUDGETS (default 1,2,4,8,16,32,64,128). One budget = one call of the suite per row; outputs land in
# results/expanse_policy/<jobid>_paperR3_<J>/ with a b<budget> suffix.
#   EXPANSE_ACCOUNT=... ./expanse.sh run --bench --time HH:MM:SS -- bash scripts/remote/expanse/paper_scaling_review3.sh
#   DRY=1 bash scripts/remote/expanse/paper_scaling_review3.sh   prints the calls; the per-call estimates use the
#   32-thread timings of the table, so they are not walltime predictions at other budgets.
set -u
cd "$(dirname "$0")/../../.." || exit 1
BUDGETS="${BUDGETS:-1,2,4,8,16,32,64,128}"
CAMPAIGN_SAMPLES="${CAMPAIGN_SAMPLES:-128}"
S=scripts/remote/expanse/paper_suite_review3.sh
rc=0
step() { echo "[scaling $(date -Iseconds)] $*"; "$@" || rc=1; }
step env ROWS=p1_4096sat MODES=serial BUDGET=1 PROCESS_WORKERS=1 OUT_SUFFIX=_serial bash $S J1
step env ROWS=p4_mars32 MODES=serial BUDGET=1 PROCESS_WORKERS=1 MC_SAMPLES=$CAMPAIGN_SAMPLES OUT_SUFFIX=_serial bash $S J2
for b in ${BUDGETS//,/ }; do
  step env ROWS=p1_4096sat MODES=predictive,rhs_satellite BUDGET=$b PROCESS_WORKERS=$b OUT_SUFFIX=_b$b bash $S J1
  step env ROWS=p4_mars32 MODES=outer_process,predictive BUDGET=$b PROCESS_WORKERS=$b MC_SAMPLES=$CAMPAIGN_SAMPLES OUT_SUFFIX=_b$b bash $S J2
done
exit $rc
