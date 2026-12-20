# LongHap

### Table of Contents

- [Description of LongHap](#description-of-longhap)
- [Installation](#installation)
- [Requirements](#requirements)
- [Exemplary Usage](#exemplary-usage)
- [Outputs](#outputs)
- [Preparation of Inputs](#preparation-of-inputs)
- [Comparison to other phasing tools](#comparison-to-other-phasing-tools)
- [Computational requirements](#computational-requirements)
- [Citation](#citation)
- [AI disclaimer](#ai-disclaimer)
- [Contact](#contact)

### Description of LongHap

LongHap is a read-based variant phasing algorithm that integrates methylation signals native to long-read sequencing data, such as PacBio Revio HiFi and ONT sequencing, into a unified framework. As input, LongHap requires variant calls in VCF format, aligned sequencing reads in BAM format, and, optionally, methylation calls. LongHap then uses a stepwise approach to co-phase SNVs, INDELs, and SVs. First, LongHap phases pairs of variants based on sequence information, embedding complex and low-support variants into the broader haplotype context using graph theory, that is, loopy belief propagation. In a second step, LongHap identifies differentially methylated sites on the fly and leverages them as additional, phase-informative markers to resolve variant pairs that could not be confidently phased based on sequence information alone, extending initially inferred phase blocks. Finally, LongHap outputs a phased VCF and, optionally, haplotagged read alignments and the set of differentially methylated sites used for phasing.

### Installation

<details open>
    
<summary>Install with <code>pip</code></summary>
    
```commandline
pip install longhap
longhap --help
```
</details>

<details open>
<summary>Install with <code>conda</code></summary>

```commandline
conda install bioconda::longhap
longhap --help
```
</details>


<details>
<summary>or install with <code>uv</code></summary>
    
```commandline
uv tool install longhap
longhap --help
```
</details>

<details>
<summary> or <code>git clone</code> and install locally</summary>
    
```commandline
git clone https://github.com/AkeyLab/LongHap.git
cd LongHap/
pip install -e .
longhap --help
```
</details>

### Requirements

LongHap's only requirements are Python >= 3.11 with the following packages installed:
- cyvcf2 >= 0.31.4
- pysam >= 0.23.3
- numpy >= 2.4.1
- pandas >= 2.3.3
- pyarrow >= 22.0.0
- scipy >= 1.17.0
- pyfaidx >= 0.9.0.3
- tqdm >= 4.67.1


### Exemplary Usage

LongHap takes the following files as inputs:
- A VCF file with variant calls
- A BAM file with aligned reads
- Reference fasta file
- (Optional) A BED file with methylation calls

If only a VCF and a BAM file are provided, LongHap will phase variants based on
sequence information alone, similarly to WhatsHap, HapCUT2, or LongPhase. If a
BED file with methylation calls is provided, LongHap will additionally leverage
methylation information to phase variants that could not be phased based on
sequence information alone.

#### Fetching the example data

We provide toy data for chromosome 1 (chr1:10,000,000-15,000,000) of HG002 to
try out LongHap. If you cloned the repository, the data is already in the
`example/` directory. Otherwise, download it from the latest release into an
`example/` sub-directory of your current working directory:

```commandline
wget -qO- https://github.com/AkeyLab/LongHap/releases/latest/download/example.tar.gz | tar -xz
```

#### Variant phasing based on sequence information alone:

You can run LongHap on the example data like this :

```commandline
longhap \
    --vcf example/deepvariant.vcf.gz \
    --bam example/pacbio.bam \
    --reference example/toy_reference.fa \
    --chrom chr1 \
    --pacbio \
    -o example/phased_variants.vcf.gz \
    --verbose
```

#### Variant phasing based on sequence and methylation information:

Methylation data can be used for phasing with the `--methylation_calls` flag :

```commandline
longhap \
    --vcf example/deepvariant.vcf.gz \
    --bam example/pacbio.bam \
    --methylation_calls example/methylation.bed \
    --reference example/toy_reference.fa \
    --chrom chr1 \
    --pacbio \
    -o example/phased_variants.vcf.gz \
    --verbose
```


### General phasing options  

When using ONT data, replace the `--pacbio` flag with `--ont`. When you want to phase SNVs only, add the `--snvs_only` flag. When you want to phase multiallelic variants, add the `--multiallelics` flag.

With `--ont`, LongHap calls SNV alleles from a read by matching the 3-mer centered on the variant, which guards against ONT's context-dependent base-calling errors. Variants whose 3-mer evidence fails the strand filter are then retried by matching the variant base alone. This fallback is on by default (for both ONT and UL-ONT data) and raises the fraction of phased SNVs considerably without changing the switch error rate between the variants that were already phased. Add `--no_ont_snv_fallback` to restore the stricter 3-mer-only behaviour. The flag has no effect on PacBio data.

By default, LongHap only uses primary alignments. Add `--use_supplementary` to also use supplementary alignments, so that a read split across several alignments can link the variants on each piece. `--supplementary_distance` sets the furthest apart, in bp, two variants resolved by different alignments of the same read may be and still be linked [100000]; set it to 0 to remove the limit.

By default, LongHap re-estimates the transitions around INDELs, SVs and low-support variants with loopy belief propagation, embedding them into the broader haplotype context. Add `--no_lbp` to skip this step and use only the transitions between adjacent variant pairs. This flag is intended for ablation analyses and is not recommended for regular use.

By default, we exclude SVs > 50000 bp. This threshold can be adjusted with the `--max_allele_length` flag.

To exclude variants with very low support for the minor allele, use the `--min_allele_count` and `--min_allele_count_meth` flags. By default, these flags are set to 1 and 2, meaning that at least the minor allele for a variant must be supported by 1 and 2 reads to be considered for phasing and methylation phasing, respectively.

The `--min_base_quality` flag makes LongHap ignore read bases at heterozygous SNVs whose base quality is at or below the given threshold. We recommend keeping the default of 0 for both PacBio and ONT data.

When phasing a multi-sample VCF, LongHap phases the first sample by default. Use the `--sample` flag to select a different one by name.

The `--llr_thresh` flag sets the log-likelihood ratio threshold used for two decisions: whether a CpG site is confidently methylated or unmethylated on a haplotype, and whether a read can be assigned to a haplotype from its methylation pattern or from its allelic states. It defaults to 3, i.e. odds of 1000:1. Raising it makes both decisions more conservative — fewer sites are called differentially methylated and fewer reads are haplotagged, so LongHap connects fewer phase blocks but is more confident in the ones it does connect. Note that this is a threshold on a likelihood *ratio*, so it does not need to be retuned as coverage changes.

The two methylation decisions can also be tuned separately from `--llr_thresh`:
- `--dms_llr_thresh` sets the threshold for calling a CpG methylated or unmethylated on each haplotype, i.e. for defining differentially methylated sites (DMSs). It defaults to `--llr_thresh`.
- `--read_llr_thresh` sets the threshold for assigning a read that carries no informative variant to a haplotype from its methylation pattern. It defaults to `--llr_thresh`.
- `--min_cpg_coverage` sets the minimum read coverage (both haplotypes pooled, as reported by pb-CpG-tools or modkit) for a CpG to be considered as a candidate DMS [10].

`--llr_thresh` still sets the threshold for assigning reads by their allelic states. Lowering any of these three values lets LongHap connect more phase blocks. In samples with weak haplotype-specific methylation, though, the extra connections are close to random, so we recommend keeping the defaults. For example:

```commandline
longhap --vcf example/deepvariant.vcf.gz --bam example/pacbio.bam --methylation_calls example/methylation.bed \
    --reference example/toy_reference.fa --chrom chr1 --pacbio -o example/phased_variants.vcf.gz \
    --dms_llr_thresh 2 --read_llr_thresh 2 --min_cpg_coverage 6
```

If you reuse a cached methylation transition matrix (`--output_transition_matrix_meth`), add `--force` or delete the file when changing these options. Otherwise, the cached matrix is loaded and the new values have no effect.

The `--error_rate` flag sets the per-base sequencing error rate assumed when haplotagging reads against the inferred haplotypes. The default of 1e-3 suits PacBio HiFi data; a higher value is appropriate for noisier data and makes individual base mismatches count for less when assigning a read.

The `--max_meth_distance` flag sets how far either side of an ambiguous transition LongHap searches the CpG pileup for informative sites, in bp [5000]. Widening it lets the methylation step reach further to bridge a gap, at the cost of runtime and memory, since more candidate sites are scored per transition. Note that methylation can only bridge a junction when reads from *both* sides overlap a shared differentially methylated site, so widening this window does not help across a genuinely read-free gap.

To require more support for the minor allele specifically when methylation information is used, set `--min_allele_count_meth` [2]. This is applied on top of `--min_allele_count` and gates whether a methylation-derived transition is written at all.

`--min_meth_difference` sets the minimum difference between the two haplotypes in mean per-read methylation log-likelihood ratio for a CpG site to count as differentially methylated [0, disabled]. Raising it lowers the error rate of the connections methylation makes, but it sharply reduces how many connections are made, which increases the overall error. We recommend leaving it at 0.

#### The complete list of options
```
longhap -h
usage: longhap [-h] [--version] --vcf VCF -b BAM -r REFERENCE -c CHROM [-m METHYLATION_CALLS] [--snvs_only] [--multiallelics] [--ont] [--pacbio] [--no_ont_snv_fallback] [--no_lbp]
                  [--max_allele_length MAX_ALLELE_LENGTH] [--min_allele_count MIN_ALLELE_COUNT] [--min_allele_count_meth MIN_ALLELE_COUNT_METH] [--min_base_quality MIN_BASE_QUALITY]
                  [--min_mapq MIN_MAPQ] [--use_supplementary] [--supplementary_distance DIST] [--min_meth_difference D] [--sample SAMPLE] [--llr_thresh LLR_THRESH] [--dms_llr_thresh T]
                  [--read_llr_thresh T] [--min_cpg_coverage N] [--error_rate ERROR_RATE]
                  [--max_meth_distance MAX_METH_DISTANCE] -o OUTPUT_VCF [--output_bam OUTPUT_BAM] [--output_read_assignments OUTPUT_READ_ASSIGNMENTS] [--output_blocks OUTPUT_BLOCKS]
                  [--output_transition_matrix OUTPUT_TRANSITION_MATRIX] [--output_transition_matrix_meth OUTPUT_TRANSITION_MATRIX_METH] [--output_read_states OUTPUT_READ_STATES]
                  [--output_variant_read_mapping OUTPUT_VARIANT_READ_MAPPING] [--output_allele_coverage OUTPUT_ALLELE_COVERAGE] [--output_unphaseable_variants OUTPUT_UNPHASEABLE_VARIANTS]
                  [--output_differentially_methylated_sites OUTPUT_DIFFERENTIALLY_METHYLATED_SITES] [--use_all_methylated_sites] [--force] [--log LOG] [-v]

options:
  -h, --help            show this help message and exit
  --version             show program's version number and exit
  --vcf VCF             Input VCF with called variants
  -b BAM, --bam BAM     Sorted alignment bam
  -r REFERENCE, --reference REFERENCE
                        Reference fasta. Must be indexed with samtools faidx
  -c CHROM, --chrom CHROM
                        Chromosome
  -m METHYLATION_CALLS, --methylation_calls METHYLATION_CALLS
                        Methylation calls from pileup model
  --snvs_only           Whether to phase SNVs only [False]
  --multiallelics       Also phase multiallelic variants or not [False]
  --ont                 Data is Oxford Nanopore data [False]
  --pacbio              Data is PacBio HiFi data [False]
  --no_ont_snv_fallback
                        ONT only: phase SNVs from 3-mer matches alone. By default a variant whose 3-mer evidence fails the strand filter is retried with single-base matches [use fallback]
  --no_lbp              Do not re-estimate transitions around INDELs, SVs and low-support variants with loopy belief propagation; use the adjacent-pair transitions only. Intended for ablation analyses [use loopy belief propagation]
  --max_allele_length MAX_ALLELE_LENGTH
                        Maximum length of alleles to consider for phasing in bp [50000]
  --min_allele_count MIN_ALLELE_COUNT
                        How many examples of the minor allele must be present in the reads to consider the variant for phasing [1]
  --min_allele_count_meth MIN_ALLELE_COUNT_METH
                        How many examples of the minor allele must be present in the reads to consider the variant for methylation phasing [2]
  --min_base_quality MIN_BASE_QUALITY
                        Bases at or below this quality are ignored. Only affects SNV phasing. 0 is recommended for both PacBio and ONT data [0]
  --min_mapq MIN_MAPQ   Minimum mapping quality to consider a read for phasing [20]
  --use_supplementary   Also use supplementary alignments [ignore them]
  --supplementary_distance DIST
                        With --use_supplementary, do not link two variants resolved by different alignments of one read more than DIST bp
                        apart. 0 removes the limit [100000]
  --min_meth_difference D
                        Minimum difference between the haplotypes in mean per-read methylation log-likelihood ratio for a site to count as
                        differentially methylated. Increasing it reduces the error rate of new connections made but drastically reduces
                        the number of connections made, increasing overall error. 0 disables it [0]
  --sample SAMPLE       Sample to phase in a multi-sample VCF [first sample]
  --llr_thresh LLR_THRESH
                        Log-likelihood ratio threshold for determining methylation states, and read haplotagging [3]
  --dms_llr_thresh T    Log-likelihood ratio threshold for calling the methylation state of a CpG on each haplotype, which defines differentially methylated sites [--llr_thresh]
  --read_llr_thresh T   Log-likelihood ratio threshold for assigning a read not anchored by variants to a haplotype based on its methylation [--llr_thresh]
  --min_cpg_coverage N  Minimum read coverage (both haplotypes pooled) for a CpG to be considered as a differentially methylated site [10]
  --error_rate ERROR_RATE
                        Per-base error rate assumed when haplotagging reads [1e-3]
  --max_meth_distance MAX_METH_DISTANCE
                        Search window around an uncertain transition for methylation calls [5000]
  -o OUTPUT_VCF, --output_vcf OUTPUT_VCF
                        Output phased vcf
  --output_bam OUTPUT_BAM
                        Output haplotagged bam
  --output_read_assignments OUTPUT_READ_ASSIGNMENTS
                        Haplotype assignments for each read
  --output_blocks OUTPUT_BLOCKS
                        Haplotype blocks in bed format
  --output_transition_matrix OUTPUT_TRANSITION_MATRIX
                        If provided transition matrix will be saved to this file as numpy array (.npz). Allows faster re-runs.
  --output_transition_matrix_meth OUTPUT_TRANSITION_MATRIX_METH
                        If provided transition matrix filled in with methylation data will be saved to this file as numpy array (.npz). Allows faster re-runs.
  --output_read_states OUTPUT_READ_STATES
                        If provided read states will be saved to this file as json. Allows faster re-runs.
  --output_variant_read_mapping OUTPUT_VARIANT_READ_MAPPING
                        If provided read names covering a specific variant will be saved to this file as json. Allows faster re-runs.
  --output_allele_coverage OUTPUT_ALLELE_COVERAGE
                        If provided allele coverage will be saved to this file as npz (.npz). Sites with one allele absent from reads will be ignored. Allows faster re-runs.
  --output_unphaseable_variants OUTPUT_UNPHASEABLE_VARIANTS
                        If provided unphaseable variants will be saved to this file as npz. Allows faster re-runs.
  --output_differentially_methylated_sites OUTPUT_DIFFERENTIALLY_METHYLATED_SITES
                        Write differentially methylated files used by longhap to infer transitions to file
  --use_all_methylated_sites
                        Whether to use all methylated sites or not. If False, at most 25,000 methylated sites per transition are used. This guarantees fast runtimes and does not seem to sacrifice accuracy. [False]
  --force               If transition matrix output is provided and file already exists this file will be loaded by default unless --force is set. Then the transition matrix will be re-inferred.
  --log LOG             Log file
  -v, --verbose         Print logging information to stdout
```

### Outputs

LongHap outputs a phased VCF file by default. Optionally, it can also output a haplotagged BAM file, haplotype assignments per read, a BED file with haplotype blocks, methylated sites used for phasing, and various intermediate files that can be used to speed up re-runs (mostly for debugging purposes).

#### Phased VCF 

LongHap stores the phase information in the `GT` field and the phase block coordinates in the `PS` field of the output VCF file. Three further `FORMAT` fields describe how each variant was connected to the previous phased variant in the same block. That variant is not necessarily the adjacent heterozygous variant: variants LongHap could not phase are skipped.

- `MP` is 1 if the phase of this variant relative to the previous phased variant in the same block was inferred from methylation, and 0 if it was inferred from sequence.
- `NMP` is the number of methylation-inferred connections between the first variant of the phase block and this variant.
- `TP` is the transition probability of that connection: the entry of the row-normalized transition matrix for the two haplotype states the Viterbi path chose. Because the transition matrices are symmetric, this is the larger of the probabilities of keeping and switching phase, so it lies between 0.5 and 1. It is the probability LongHap used to phase the variant, whether the connection came from sequence or from methylation. It is not a calibrated error probability. In particular, a connection supported by a few unanimous reads gets a `TP` close to 1, just like one supported by many.

All four fields are `.` for variants that were not phased. `TP` is also `.` for the first variant of each phase block, which has no previous variant to connect to. Without `--methylation_calls`, `MP` and `NMP` are always 0. In the excerpt below (from the example data, run with methylation), the block starts at 10,777,732, so that variant has no `TP`. The variant at 10,950,498 was joined to the block by methylation, with a transition probability of 0.70. The variants after it are connected by sequence again (`MP=0`), while `NMP` keeps counting the one methylation join upstream of them.

```
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	default
chr1	10777732	.	T	A	27.2	PASS	.	GT:GQ:DP:AD:VAF:PS:MID:PL:MP:NMP:TP	1|0:27:39:27,12:0.307692:10777732:deepvariant:27,0,38:0:0:.
...
chr1	10898434	.	C	G	33.5	PASS	.	GT:GQ:DP:AD:VAF:PS:MID:PL:MP:NMP:TP	1|0:33:27:17,10:0.37037:10777732:small_model:33,0,49:0:0:1
chr1	10914346	.	CTT	C	99	PASS	.	GT:GQ:DP:AD:VAF:MID:PL:PS:MP:NMP:TP	1|0:39:32:2,15:0.46875:deepvariant:99,79,67:10777732:0:0:1
chr1	10950235	.	T	G	55.8	PASS	.	GT:GQ:DP:AD:VAF:MID:PL:PS:MP:NMP:TP	1/1:49:43:0,43:1:small_model:55,50,0:.:.:.:.
chr1	10950498	.	C	T	45.9	PASS	.	GT:GQ:DP:AD:VAF:PS:MID:PL:MP:NMP:TP	0|1:46:42:26,16:0.380952:10777732:small_model:45,0,65:1:1:0.698529
chr1	10951464	.	G	A	45.3	PASS	.	GT:GQ:DP:AD:VAF:PS:MID:PL:MP:NMP:TP	1|0:44:42:16,26:0.619048:10777732:small_model:45,0,49:0:1:1
chr1	10956398	.	AACAC	A	99	PASS	.	GT:GQ:DP:AD:VAF:MID:PL:PS:MP:NMP:TP	0|1:52:35:2,16:0.457143:deepvariant:99,52,75:10777732:0:1:0.884911
```

#### Additional outputs

If `--output_blocks` is specified, LongHap will also write the phase block coordinates to the specified BED file, one line per phase block. Each block runs from its first to its last phased variant, so the blocks match the `PS` sets in the phased VCF. Note that the second and third columns are the 1-based VCF positions of these two variants, not 0-based BED coordinates.

A haplotagged bam file can be requested using `--output_bam`. In the optional haplotagged BAM file, LongHap adds a custom `HP` tag to each read, indicating the haplotype assignment of the read.

If `--output_read_assignments` is specified, LongHap will write a TSV file with the haplotype assignments for each read. The file has three columns: read name, haplotype assignment (H1, H2, or none), and phase block index.

### Preparation of Inputs

#### Variant calls

A VCF file generated with any variant caller of your choice works. We chose to use [DeepVariant](https://github.com/google/deepvariant) to call small variants and [Sniffles2](https://github.com/fritzsedlazeck/Sniffles) to call large variants. We then merged the calls into one VCF file. **For optimal performance, we recommend that the final VCF file is left-aligned and multiallelic sites are merged, using `bcftools norm -m+`.**

#### Alignments

For the BAM file, we recommend using [minimap2](https://github.com/lh3/minimap2) to align the reads to the reference genome, but any aligner will do. **If you want to harness methylation information, make sure to use an aligner that preserves the necessary tags, that is, `MM` and `ML` tags.** For example, starting from a raw PacBio HiFi BAM file and using minimap2 this can be achieved like this:
```commandline
samtools fastq -T 'ML,MM' raw.pacbio.bam > raw.pacbio.fastq
minimap2 -ax map-hifi -y reference.fasta raw.pacbio.fastq
```
The `-y` flag tells minimap2 to retain the tags present in the fastq file. 

#### Methylation state calls

To leverage methylation information for phasing, LongHap also requires methylation calls in the form of a BED file. For PacBio HiFi data, LongHap expects the file to be generated with `aligned_bam_to_cpg_scores` from [pb-cpg-tools](https://github.com/PacificBiosciences/pb-CpG-tools), with the first seven rows being skipped as they are comments. For ONT and UL-ONT data, LongHap expects this file to be generated with `modkit`. See below for details on how to generate these files. Specifically, we recommend this command:

```commandline
aligned_bam_to_cpg_scores \
    --bam raw.pacbio.bam \
    --output-prefix raw.pacbio.methylation \
    --threads 16
```

This will generate a file called `raw.pacbio.methylation.combined.bed.gz`.

For ONT and UL-ONT data, LongHap expects methylation states to be determined with `modkit`. Specifically, we recommend this command:

```commandline
modkit pileup \
    raw.ont.bam \
    raw.ont.methylation.combined.bed.gz \
    --combine-strands \
    --modified-bases 5mC \
    --cpg \
    --ref ref.fa \
    --bgzf \
    -t 16
```

This will generate a file called `raw.ont.methylation.combined.bed.gz`.

### Comparison to other phasing tools

We benchmarked LongHap and other tools on HG002, using publicly available PacBio HiFi, ONT, and UL-ONT data. LongHap's main strength is phasing INDELs and SVs: across all three data types, it phases far more of them than LongPhase at a similar switch error rate, and does so with a lower switch error rate than WhatsHap, HapCUT2, and MethPhaser (F). For SNVs, LongHap without methylation is competitive with the most accurate tools on PacBio HiFi and ONT data. LongPhase usually achieves the lowest SNV switch error rate, partly by leaving more variants unphased (B). Adding methylation extends LongHap's phase blocks on PacBio HiFi and ONT data at the cost of a moderately higher switch and Hamming error rate (A, C & E). MethPhaser, which refines the phasing of another tool (e.g., WhatsHap) using methylation information, yields longer phase blocks than LongHap but with a higher error rate. On UL-ONT data, LongHap's SNV phasing is less accurate than that of WhatsHap and LongPhase.

#### PacBio HiFi data (38x coverage, Read length N50: 18 kb)
Without methylation, LongHap achieves the lowest median SNV switch error rate of all tools, slightly below LongPhase, while phasing more SNVs than LongPhase (A & B). Its Hamming error rate is comparable to that of WhatsHap, HapCUT2, and LongPhase (C). Methylation increases LongHap's phase block N50 by about a third, while its switch error rate rises to the level of WhatsHap's (A & E). WhatsHap + MethPhaser achieves longer phase blocks, but with higher switch and Hamming error rates (A, C & E). LongHap phases about 95% of INDELs and SVs with the same switch error rate as LongPhase, which phases only about 84% of them (F).

![figures/performance_pacbio.png](figures/performance_pacbio.png)

#### ONT R10.4.1 Dorado base calling data (45x coverage, Read length N50: 29 kb)
Without methylation, LongHap achieves a lower SNV switch error rate than WhatsHap and HapCUT2 and a comparable Hamming error rate, but a higher error rate than LongPhase (A & C). LongHap phases more SNVs than LongPhase but slightly fewer than WhatsHap and HapCUT2 (B). Methylation increases LongHap's phase block N50 by about 40%, at the cost of higher switch and Hamming error rates (A, C & E). WhatsHap + MethPhaser achieves somewhat longer phase blocks with similar Hamming and higher switch error rates (A, C & E). LongHap phases about 92% of INDELs and SVs at a switch error rate close to LongPhase's, which phases fewer than 70% of them (F).

![figures/performance_ont.png](figures/performance_ont.png)

#### UL-ONT R10.4.1 Dorado base calling data (44x coverage, Read length N50: 111 kb)
LongHap's SNV switch error rate is lower than HapCUT2's but about twice WhatsHap's and well above LongPhase's (A), and its Hamming error rate is substantially larger than for all other tools (C & D). LongHap phases more SNVs than LongPhase, but fewer than WhatsHap and HapCUT2 (B). Methylation increases phase block N50 only modestly on this data (E). For INDELs and SVs, LongHap remains competitive: it phases about 92% of them with a lower switch error rate than WhatsHap, HapCUT2, and MethPhaser, and phases far more of them than LongPhase (F).

![figures/performance_ul_ont.png](figures/performance_ul_ont.png)

#### Variability across individuals
How much methylation helps phasing depends on the individual. Besides HG002, we phased six HPRC samples (HG00609, HG00658, HG00738, HG01099, HG02723, HG02615) from PacBio HiFi data and evaluated them against their haplotype-resolved assemblies. HG002 has stronger haplotype-specific methylation than the other six, and only in HG002 are methylation-based block connections clearly better than chance (24% of LongHap's connections are wrong). In the other six individuals, 38–53% of the connections made by either LongHap or MethPhaser are wrong, close to the 50% expected for random orientation.

The two methods respond to this weak signal differently. LongHap only connects blocks when the methylation evidence supports it, so it makes few connections in these samples: 93–389 per genome. Its within-block SNV switch error rate therefore rises by only 4–15% over the sequence-only baseline. MethPhaser, applied to the same baseline, makes 3–11 times as many connections (450–1,828 per genome) with similar error rates, and its within-block switch error rate rises by 15–76%. MethPhaser's larger phase block N50 gains in these samples (9.5–16.3% versus 1.5–6.4% for LongHap) therefore come largely from connections that are close to random. Benchmarking on HG002 alone overstates how much methylation improves phasing in other individuals.

![figures/performance_across_individuals.png](figures/performance_across_individuals.png)

The analysis and its data sources are described in [benchmarking/README.md](benchmarking/README.md#population-level-analysis).


### Computational requirements

LongHap phases in <35 minutes using a single thread and <10 Gb of memory. The exact requirements depend on sequencing coverage, the number of heterozygous variants, and density of methylated sites.
Below we provide the run times for phasing chromosome 1 of HG002 using PacBio HiFi, ONT, and UL-ONT data.

| Data type     | Coverage | Read length N50 | LongHap Mode | Time (hh:mm:ss) | Memory (Gb) |
|---------------|----------|------------------|--------------|-----------------|-------------|
| PacBio HiFi   | 38x      | 18 kb           | Sequence only | 00:04:16        | 1.4         |
| PacBio HiFi   | 38x      | 18 kb           | Sequence + Methylation | 00:10:57        | 15.2        |
| ONT R10.4.1   | 45x      | 29 kb           | Sequence only | 00:10:34        | 1.7         |
| ONT R10.4.1   | 45x      | 29 kb           | Sequence + Methylation | 00:17:34        | 23.6        |
| UL-ONT R10.4.1| 44x      | 111 kb          | Sequence only | 00:16:21        | 1.5         |
| UL-ONT R10.4.1| 44x      | 111 kb          | Sequence + Methylation | 00:21:36        | 9.9        |

### Citation

Aaron Pfennig and Joshua M. Akey, Methylation-aware long-read phasing significantly improves genome-wide haplotype reconstruction, *bioRxiv*, 2026, [https://doi.org/10.64898/2026.03.11.710820](https://doi.org/10.64898/2026.03.11.710820)

### AI disclaimer

The idea and initial versions of LongHap were produced entirely by Aaron Pfennig. Claude Code was used to surface bugs and generate a wrapper script to evaluate phasing accuracy. While reviewed and tested by human developers, the software is provided 'as is,' without warranty of any kind.

### Contact

Aaron Pfennig, apfennig at princeton.edu

