#!/bin/bash
# Runs everything locally with at most NJOBS concurrent processes (default 16).
#   1. snapshot inputs   2. ML histograms   3. LongHap per sample x chromosome x condition   4. evaluation
set -euo pipefail
cd "$(dirname "$0")"; source config.sh
NJOBS=${NJOBS:-16}
# LongHap peaks at up to 16 GB (chr1) and della-vis1 caps each user at 120 GB: 5 at a time
NJOBS_LH=${NJOBS_LH:-5}
# xargs aborts the whole stage when a command exits 255; map every failure to 1 and log it instead
export PY
run() { "$@" || { echo "FAILED: $*" >&2; return 1; }; }; export -f run
$PY make_ablation_longhap.py ../../longhap.py longhap_ablation.py
./snapshot_inputs.sh
printf '%s\n' "${SAMPLES[@]}" | xargs -P 7 -I{} $PY -I ml_distribution.py {}
jobs=$(for cond in "${!CONDITIONS[@]}"; do for s in "${SAMPLES[@]}"; do for c in $CHROMS; do echo "$s $c $cond"; done; done; done)
# largest chromosomes first so the tail of the run is short
echo "$jobs" | sort -k2,2n | xargs -P $NJOBS_LH -L 1 bash -c 'run ./run_longhap.sh "$@"' _ || echo "some LongHap jobs failed; see *.time files"
echo "$jobs" | xargs -P $NJOBS -L 1 bash -c 'run ./evaluate.sh "$@"' _ || echo "some evaluations failed; see *.evaluation.log"
printf "%s\n" "${SAMPLES[@]}" | while read s; do for cond in "${!CONDITIONS[@]}"; do echo "$s $cond"; done; done | xargs -P $NJOBS -L 1 bash -c 'run $PY -I junctions.py "$@"' _ || echo "some junction tables failed"
$PLOTPY -I summarize.py
