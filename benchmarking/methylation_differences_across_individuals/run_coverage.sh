#!/bin/bash
# Coverage ablation: LLR thresholds fixed at 3, minimum pooled CpG coverage for candidate DMS lowered to 8, 6, 4
# (10 = new_d3_r3 from run_all.sh). Same steps as run_all.sh, restricted to these conditions.
set -euo pipefail
cd "$(dirname "$0")"; source config.sh
NJOBS=${NJOBS:-16}; NJOBS_LH=${NJOBS_LH:-5}   # LongHap peaks at ~16 GB; della-vis1 caps a user at 120 GB
COV_CONDS=(new_d3_r3_c8 new_d3_r3_c6 new_d3_r3_c4)
export PY
run() { "$@" || { echo "FAILED: $*" >&2; return 1; }; }; export -f run
$PY make_ablation_longhap.py ../../longhap.py longhap_ablation.py
jobs=$(for cond in "${COV_CONDS[@]}"; do for s in "${SAMPLES[@]}"; do for c in $CHROMS; do echo "$s $c $cond"; done; done; done)
echo "$jobs" | sort -k2,2n | xargs -P $NJOBS_LH -L 1 bash -c 'run ./run_longhap.sh "$@"' _ || echo "some LongHap jobs failed"
echo "$jobs" | xargs -P $NJOBS -L 1 bash -c 'run ./evaluate.sh "$@"' _ || echo "some evaluations failed"
for s in "${SAMPLES[@]}"; do for cond in "${COV_CONDS[@]}"; do echo "$s $cond"; done; done | \
  xargs -P $NJOBS -L 1 bash -c 'run $PY -I junctions.py "$@"' _ || echo "some junction tables failed"
$PLOTPY -I summarize_coverage.py
