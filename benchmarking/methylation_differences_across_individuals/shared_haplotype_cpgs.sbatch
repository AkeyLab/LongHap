#! /bin/bash
#SBATCH --job-name=shared_cpgs
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=14
#SBATCH --mem-per-cpu=8G
#SBATCH --time=2:00:00
#SBATCH --output=shared_cpgs_%j.out
#SBATCH --error=shared_cpgs_%j.err
# Rebuild the shared haplotype-resolved CpG set across all 7 samples (incl. HG002 dipcall-truth pileups).
# Submit with --dependency=afterok:<HG002 haplotag job> after ground_truth_haplotags_population.sbatch --array=6.
set -euo pipefail
/projects/AKEY/akey_vol2/apfennig/micromamba/envs/snakemake/bin/python \
    /home/ap7577/LongHap/benchmarking/methylation_differences_across_individuals/shared_haplotype_cpgs.py --threads 14
