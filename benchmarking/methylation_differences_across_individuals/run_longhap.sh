#!/bin/bash
# run_longhap.sh SAMPLE CHROM CONDITION: LongHap with methylation, reusing the snapshot's read-based cache.
set -euo pipefail
source "$(dirname "$0")/config.sh"
s=$1; c=$2; cond=$3
S=$BASE/$s/longhap_ablation/snapshot; O=$BASE/$s/longhap_ablation/$cond; mkdir -p $O
out=$O/$P.chr$c.longhap_meth_phased.vcf.gz
[ -s $out.tbi ] && exit 0
# a killed earlier attempt can leave a partial VCF or a methylation matrix that LongHap would reload: start clean
rm -rf $out $O/$P.chr$c.longhap_meth_transition_mat_meth.npz $O/$P.chr$c.longhap_meth_diff_meth_sites.tab $O/$P.chr$c.longhap_meth_blocks.bed $O/.cache_chr${c}_*
# private copies of the cache so concurrent conditions never share a file LongHap could rewrite
T=$(mktemp -d $O/.cache_chr${c}_XXXX)
for x in transition_mat_variants.npz read_states.json variant_read_mapping.json unphaseable_variants.npz allele_coverage.npz; do
  ln $S/$P.chr$c.longhap_meth_$x $T/$x 2>/dev/null || cp $S/$P.chr$c.longhap_meth_$x $T/$x
done
/usr/bin/time -v $PY -I $HERE/longhap_ablation.py --vcf $S/$P.chr$c.vcf.gz -b $BASE/$s/alignments/hifi_reads_to_hs1.minimap2.bam \
  -c chr$c -r $REF -o $out --pacbio -m $BASE/$s/alignments/hifi_reads_to_hs1.minimap2.methylation.combined.bed.gz \
  --output_blocks $O/$P.chr$c.longhap_meth_blocks.bed \
  --output_transition_matrix $T/transition_mat_variants.npz --output_read_states $T/read_states.json \
  --output_variant_read_mapping $T/variant_read_mapping.json --output_unphaseable_variants $T/unphaseable_variants.npz \
  --output_allele_coverage $T/allele_coverage.npz \
  --output_transition_matrix_meth $O/$P.chr$c.longhap_meth_transition_mat_meth.npz \
  --output_differentially_methylated_sites $O/$P.chr$c.longhap_meth_diff_meth_sites.tab \
  --log $O/$P.chr$c.longhap_meth.log ${CONDITIONS[$cond]} > $O/$P.chr$c.longhap_meth.time 2>&1
rm -rf $T
[ -s $out.tbi ] || $TABIX -f -p vcf $out
