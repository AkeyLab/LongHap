#!/bin/bash
# Copy the Dec 9 pipeline inputs/outputs each sample needs into {sample}/longhap_ablation/snapshot/,
# so the ablation is unaffected by later pipeline reruns. Per chromosome:
#   input VCF, the no-methylation baseline (annotated) and its phased-site list, the read-based phasing
#   cache written by the longhap_meth run (lets LongHap skip straight to the methylation step), and the
#   pipeline's own longhap_meth result (to validate that new_d3_r3 reproduces it).
set -euo pipefail
source "$(dirname "$0")/config.sh"
for s in "${SAMPLES[@]}"; do
  D=$BASE/$s/longhap_ablation/snapshot; mkdir -p $D
  [ "$(ls $D | wc -l)" -ge 264 ] && { echo "$s snapshot exists, keeping it"; continue; }
  for c in $CHROMS; do
    cp -p $BASE/$s/$P.chr$c.vcf.gz{,.tbi} $D/
    for x in longhap_phased.annotated.vcf.gz longhap_phased.annotated.vcf.gz.tbi longhap_phased.annotated.phased_sites.tab \
             longhap_meth_phased.annotated.vcf.gz longhap_meth_phased.annotated.vcf.gz.tbi \
             longhap_meth_transition_mat_variants.npz longhap_meth_read_states.json longhap_meth_variant_read_mapping.json \
             longhap_meth_unphaseable_variants.npz longhap_meth_allele_coverage.npz; do
      cp -p $BASE/$s/longhap/$P.chr$c.$x $D/
    done
  done
  echo "$s snapshot: $(du -sh $D | cut -f1)"
done
