# Shared settings for the population ablation (sourced by the other scripts).
BASE=/scratch/gpfs/AKEY/apfennig/LongHap
SAMPLES=(HG002 HG00609 HG00658 HG00738 HG01099 HG02723 HG02615)
CHROMS=$(seq 1 22)
# condition name -> LongHap flags. old_d3_r3 = pre-8e26da6 transform; new_d3_r3 = current default.
declare -A CONDITIONS=(
  [old_d3_r3]="--ml_transform old --dms_llr_thresh 3 --read_llr_thresh 3"
  [new_d1_r1]="--ml_transform new --dms_llr_thresh 1 --read_llr_thresh 1"
  [new_d1_r2]="--ml_transform new --dms_llr_thresh 1 --read_llr_thresh 2"
  [new_d1_r3]="--ml_transform new --dms_llr_thresh 1 --read_llr_thresh 3"
  [new_d2_r1]="--ml_transform new --dms_llr_thresh 2 --read_llr_thresh 1"
  [new_d2_r2]="--ml_transform new --dms_llr_thresh 2 --read_llr_thresh 2"
  [new_d2_r3]="--ml_transform new --dms_llr_thresh 2 --read_llr_thresh 3"
  [new_d3_r1]="--ml_transform new --dms_llr_thresh 3 --read_llr_thresh 1"
  [new_d3_r2]="--ml_transform new --dms_llr_thresh 3 --read_llr_thresh 2"
  [new_d3_r3]="--ml_transform new --dms_llr_thresh 3 --read_llr_thresh 3"
  # minimum pooled CpG coverage for candidate DMS (default 10 = new_d3_r3); pileups were made with min-coverage 4
  [new_d3_r3_c8]="--ml_transform new --dms_llr_thresh 3 --read_llr_thresh 3 --min_cpg_coverage 8"
  [new_d3_r3_c6]="--ml_transform new --dms_llr_thresh 3 --read_llr_thresh 3 --min_cpg_coverage 6"
  [new_d3_r3_c4]="--ml_transform new --dms_llr_thresh 3 --read_llr_thresh 3 --min_cpg_coverage 4"
)
PY=$BASE/.snakemake/conda/7895878816531c7f335cc75e784067ff_/bin/python   # = benchmarking/envs/longhap.yaml
BCFTOOLS=/projects/AKEY/akey_vol2/apfennig/micromamba/envs/snakemake/bin/bcftools
TABIX=/projects/AKEY/akey_vol2/apfennig/micromamba/envs/longhap/bin/tabix
HERE=/home/ap7577/LongHap/benchmarking/methylation_differences_across_individuals
REF=$BASE/reference/hs1.upper.fa
EXONS=$BASE/reference/chm13v2.0_GENCODEv35_CAT_Liftoff.vep.exons.bed
P=deepvariant_sniffles_hifi_hs1.minimap2
PLOTPY=/projects/AKEY/akey_vol2/apfennig/micromamba/envs/snakemake/bin/python   # has matplotlib
