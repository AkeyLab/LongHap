#!/bin/bash
# evaluate.sh SAMPLE CHROM CONDITION: same steps as analyze_longhap_phasing.smk (norm -> shared phased sites ->
# evaluate_phasing.py with the no-methylation LongHap run as --baseline_vcf), minus the 1KGP AF annotation and
# --rare_variants: those only feed the rare-variant tables, and annotation takes >10 min per chromosome.
# The query keeps the pipeline's '.annotated' file name so junctions.py and summarize.py read one path.
set -euo pipefail
source "$(dirname "$0")/config.sh"
s=$1; c=$2; cond=$3
S=$BASE/$s/longhap_ablation/snapshot; O=$BASE/$s/longhap_ablation/$cond; q=$O/$P.chr$c.longhap_meth_phased
[ -s $q.annotated.evaluation.custom.tab ] && exit 0
$BCFTOOLS norm -m -any $q.vcf.gz -Oz -o $q.normalized.vcf.gz 2>/dev/null && $TABIX -f -p vcf $q.normalized.vcf.gz
cp $q.normalized.vcf.gz $q.annotated.vcf.gz && $TABIX -f -p vcf $q.annotated.vcf.gz
$BCFTOOLS view -g het -p -H $q.annotated.vcf.gz | cut -f1,2 > $q.annotated.phased_sites.tab
cat $S/$P.chr$c.longhap_phased.annotated.phased_sites.tab $q.annotated.phased_sites.tab | sort | uniq -c | \
  awk 'BEGIN{OFS="\t"}{if ($1 == 2) print $2, $3}' | sort -k2n > $O/shared_phased_sites_chr$c.tab
cd /home/ap7577/LongHap/benchmarking
$PY -I ./evaluate_phasing.py \
  --vcf <($BCFTOOLS norm -m -any $q.annotated.vcf.gz | $BCFTOOLS view -T <(sort -k2n $O/shared_phased_sites_chr$c.tab)) \
  --gt_vcf <($BCFTOOLS norm -r chr$c -m -any $BASE/$s/dipcall/asm.dip.vcf.gz) --annotations $EXONS \
  --summary_tsv $q.annotated.evaluation.custom.tab --gene_tsv $q.annotated.evaluation.genes.tsv \
  --switch_error_bed $q.annotated.switch_errors.custom.bed --evaluate_sv \
  --anchored_tsv $q.annotated.anchored.tsv \
  --baseline_vcf <($BCFTOOLS norm -m -any $S/$P.chr$c.longhap_phased.annotated.vcf.gz | $BCFTOOLS view -T <(sort -k2n $O/shared_phased_sites_chr$c.tab)) \
  > $q.annotated.evaluation.log 2>&1
