# Methylation differences across individuals

This directory looks at why methylation helps phasing much more in HG002 than in the six HPRC individuals (HG00609, HG00658, HG00738, HG01099, HG02723, HG02615; see [../README.md](../README.md#population-level-analysis)). It covers three questions:

1. **Do the samples differ in their raw 5mC calls?** `ml_distribution.py` builds a histogram of the raw ML values (0–255) for each sample. It uses all CpG calls from primary, MAPQ ≥ 20 reads in the same 300 random 100-kb windows (seed 1).
2. **Do the samples differ in haplotype-specific methylation?** `shared_haplotype_cpgs.py` finds the CpGs covered by at least 10 reads on each haplotype in all seven samples (≈2.2 million). It reads the pb-CpG-tools pileups made from reads haplotagged with each sample's assembly-based truth (`../ground_truth_haplotags_population.sbatch`). Comparing samples at the same sites rules out differences in coverage or in which CpGs are covered. This is Figure S13 in the manuscript.
3. **Is the weak benefit outside HG002 an artifact of LongHap's settings?** An ablation reruns LongHap's methylation step under 13 conditions (defined in `config.sh`):
   - the old (`ML / 255`, before commit 8e26da6) versus the current (`(ML + 0.5) / 256`) ML transform;
   - LLR thresholds of 1, 2 and 3 for calling a CpG differentially methylated (`--dms_llr_thresh`) and for assigning reads to a haplotype by methylation (`--read_llr_thresh`);
   - a minimum pooled CpG coverage for candidate DMSs of 8, 6 or 4, instead of the default 10 (`--min_cpg_coverage`).

`methylation_differences_across_samples.ipynb` makes the figures: ML distributions, haplotype-specific methylation, and the effects of ML scaling and of the LLR thresholds.

## Files

| File | Purpose |
|---|---|
| `config.sh` | Samples, ablation conditions, tool paths; sourced by every script |
| `make_ablation_longhap.py` | Generates `longhap_ablation.py` from `../../longhap.py` by adding the four flags above. With no new flags, its output is identical to `longhap.py`. |
| `snapshot_inputs.sh` | Copies the Dec 9 pipeline inputs and the read-based phasing cache into `{sample}/longhap_ablation/snapshot/`, so later pipeline reruns cannot change the ablation |
| `run_longhap.sh SAMPLE CHROM COND` | Reruns only LongHap's methylation step, reusing the cached read-based phasing |
| `evaluate.sh SAMPLE CHROM COND` | Same evaluation as `analyze_longhap_phasing.smk`, with the no-methylation run as baseline, but without 1KGP annotation or rare-variant scoring |
| `junctions.py SAMPLE COND` | Lists every block join and whether it is correct, so joins can be matched across conditions |
| `summarize.py`, `summarize_coverage.py` | Tables and figures in `/scratch/gpfs/AKEY/apfennig/LongHap/population_ablation_summary/`. Join counts are cross-checked against `evaluate_phasing.py`. |
| `run_all.sh`, `run_coverage.sh` | Run the LLR/transform conditions and the coverage conditions end to end |
| `shared_haplotype_cpgs.sbatch` | Slurm wrapper for `shared_haplotype_cpgs.py` (submit after the HG002 haplotagging job) |

## Running

```commandline
./run_all.sh          # NJOBS (default 16) and NJOBS_LH (default 5; LongHap peaks at ~16 GB per chromosome)
./run_coverage.sh
sbatch shared_haplotype_cpgs.sbatch
```

Condition `new_d3_r3` corresponds to the current `longhap.py` defaults and should reproduce the pipeline's `longhap_meth` output in the snapshot.
