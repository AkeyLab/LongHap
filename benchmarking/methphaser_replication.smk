"""MethPhaser's benchmarking conditions, applied to this paper's tools and data.

The main benchmark (Snakefile) aligns to CHM13 and scores against the T2T-Q100
v1.1 truth.  MethPhaser aligned to GRCh38, called SNVs with DeepVariant, and
scored against GIAB v4.2.1 inside its high-confidence regions.  This workflow
reruns WhatsHap, LongHap (with and without methylation) and MethPhaser on top of
WhatsHap and of LongHap under those conditions, for HiFi and ONT reads, and
scores each run four ways:

    truth    giab  GIAB v4.2.1, phased release (trio + Strand-seq, one PS per chromosome)
             q100  T2T-Q100 v1.1 on GRCh38 -- the main benchmark's truth
    regions  all       every variant
             highconf  only variants inside GIAB's v4.2.1 noinconsistent BED

Reading the factors against the main CHM13 run:
    CHM13/q100/all  ->  GRCh38/q100/all       reference genome (plus the VAF filter)
    GRCh38/q100/all ->  GRCh38/q100/highconf  high-confidence regions
    GRCh38/q100/highconf -> GRCh38/giab/highconf  truth set, regions held fixed
GIAB v4.2.1 only contains variants inside its benchmark regions, so giab/all is
already close to giab/highconf -- the region restriction is built into that truth.

The region restriction is applied at evaluation time to the query, baseline and
truth VCFs alike; phasing always sees the whole call set, so every condition
scores the same phased output.

As in the main benchmark, one DeepVariant call set from HiFi reads is phased with
each technology's reads, so call-set differences cannot leak into the
HiFi-vs-ONT comparison.

Run from benchmarking/:
    snakemake -s methphaser_replication.smk \\
        --configfile config/config_methphaser_replication.yaml \\
        --profile profiles/methphaser_replication --use-conda
"""
import os
import re

configfile: 'config/config_methphaser_replication.yaml'

base_results_dir = config['base_results_dir']
out = base_results_dir + config['out_subdir']
ref_dir = config['ref_dir']
seq_tech = config['seq_tech']
min_vaf = config['min_vaf']
longhap_path = config['longhap_path']
methphaser_path = config['methphaser_path']
evaluate_phasing = os.path.join(workflow.basedir, 'evaluate_phasing.py')

workdir: base_results_dir

autosomes = [str(i) for i in range(1, 23)]
phasing_methods = ['whatshap', 'longhap', 'longhap_meth',
                   'whatshap_and_methphaser', 'longhap_and_methphaser']
# the phasing a methylation method started from; its new connections are the
# joins it made on top of these blocks
baseline_of = {'longhap_meth': 'longhap',
               'whatshap_and_methphaser': 'whatshap',
               'longhap_and_methphaser': 'longhap'}
truth_sets = ['giab', 'q100']
region_sets = ['all', 'highconf']

ref_fa = ref_dir + config['reference_genome_url'].split('/')[-1].replace('.fna.gz', '.upper.fa')
truth_vcf = {'giab': ref_dir + config['giab_truth_url'].split('/')[-1],
             'q100': ref_dir + config['q100_truth_url'].split('/')[-1]}
highconf_bed = ref_dir + config['giab_bed_url'].split('/')[-1]

# every file name carries the condition that produced it
calls = out + 'deepvariant/deepvariant_hifi_grch38.chr{chrom}'
phased = out + 'phased/{seq_tech}.chr{chrom}.{method}_phased'
bam = out + 'alignments/{seq_tech}_reads_to_grch38.minimap2.bam'

wildcard_constraints:
    chrom='|'.join(autosomes),
    seq_tech='|'.join(seq_tech),
    method='|'.join(phasing_methods),
    base='whatshap|longhap',
    truth='|'.join(truth_sets),
    regions='|'.join(region_sets)


rule all:
    input:
        out + 'evaluation/summary_per_chromosome.tsv',
        out + 'evaluation/summary_genome_wide.tsv',
        out + 'evaluation/whatshap_stats_per_chromosome.tsv'


# ---------------------------------------------------------------- references

rule download_reference_genome:
    output:
        ref_dir + config['reference_genome_url'].split('/')[-1].replace('.fna.gz', '.fa')
    params:
        url=config['reference_genome_url']
    localrule: True
    shell:
        "mkdir -p $(dirname {output}); wget -qO - {params.url} | gunzip -c > {output}"

rule reference_to_upper:
    input:
        ref_dir + config['reference_genome_url'].split('/')[-1].replace('.fna.gz', '.fa')
    output:
        ref_fa
    resources:
        runtime=60,
        mem_mb=4 * 1024
    shell:
        "awk 'BEGIN{{FS=\" \"}}{{if(!/>/){{print toupper($0)}}else{{print $1}}}}' {input} > {output}"

rule index_reference:
    input:
        ref_fa
    output:
        ref_fa + '.fai'
    conda:
        'envs/samtools.yaml'
    resources:
        runtime=60,
        mem_mb=8 * 1024
    shell:
        "samtools faidx {input}"

rule download_truth:
    output:
        vcf=ref_dir + '{name}',
        tbi=ref_dir + '{name}.tbi'
    params:
        url=lambda wildcards: {os.path.basename(u): u for u in
                               (config['giab_truth_url'], config['q100_truth_url'])}[wildcards.name]
    wildcard_constraints:
        name='|'.join(re.escape(os.path.basename(config[k])) for k in ('giab_truth_url', 'q100_truth_url'))
    localrule: True
    shell:
        "wget -qO {output.vcf} {params.url}; wget -qO {output.tbi} {params.url}.tbi"

rule download_highconf_bed:
    output:
        highconf_bed
    params:
        url=config['giab_bed_url']
    localrule: True
    shell:
        "wget -qO {output} {params.url}"


# ---------------------------------------------------------------- reads

rule bam_to_fastq:
    # Primary records only: each read once, with its full soft-clipped sequence.
    # MM/ML are defined on the read as sequenced, so they stay valid when samtools
    # reverse-complements a reverse-strand record back to that orientation.
    input:
        lambda wildcards: config['source_bam'].format(seq_tech=wildcards.seq_tech)
    output:
        temp(out + 'reads/{seq_tech}_reads.fq.gz')
    conda:
        'envs/samtools.yaml'
    threads: 16
    resources:
        runtime=8 * 60,
        mem_mb=16 * 1024
    shell:
        "samtools fastq -@ {threads} -F 0x900 -T MM,ML {input} | bgzip -@ {threads} -c > {output}"

def aligner_preset(wildcards):
    return 'map-hifi' if wildcards.seq_tech == 'hifi' else 'map-ont'

rule align_reads:
    # same minimap2 settings as the main benchmark, so only the reference changes
    input:
        reads=out + 'reads/{seq_tech}_reads.fq.gz',
        ref=ref_fa,
        fai=ref_fa + '.fai'
    output:
        bam=bam,
        bai=bam + '.bai'
    params:
        preset=aligner_preset,
        tmp=out + 'alignments/tmp_{seq_tech}'
    conda:
        'envs/pbmm2.yaml'
    threads: 32
    resources:
        runtime=24 * 60,
        mem_mb=64 * 1024
    shell:
        "mkdir -p {params.tmp}; "
        "minimap2 -ax {params.preset} -I8g -p0.5 --eqx --cs -Y -L -k 19 --MD -y -t {threads} "
        "{input.ref} {input.reads} | "
        "samtools sort -@ {threads} -T {params.tmp}/sort -o {output.bam} -; "
        "samtools index -@ {threads} {output.bam}; rm -rf {params.tmp}"


# ---------------------------------------------------------------- variants

rule run_deepvariant:
    input:
        bam=out + 'alignments/hifi_reads_to_grch38.minimap2.bam',
        ref=ref_fa,
        fai=ref_fa + '.fai',
        sif=config['deepvariant_sif']
    output:
        vcf=calls + '.vcf.gz',
        tbi=calls + '.vcf.gz.tbi',
        tmp=temp(directory(out + 'deepvariant/tmp_deepvariant_{chrom}'))
    threads: 32
    resources:
        runtime=24 * 60,
        mem_mb=48 * 1024
    shell:
        "singularity exec --bind {base_results_dir} --bind /usr/lib/locale/ {input.sif} "
        "/opt/deepvariant/bin/run_deepvariant --model_type PACBIO --ref {input.ref} --reads {input.bam} "
        "--regions chr{wildcards.chrom} --output_vcf {output.vcf} --num_shards {threads} "
        "--intermediate_results_dir {output.tmp}"

rule filter_snvs:
    # the main benchmark's filters (PASS, GQ > 20, SNVs, biallelic records merged)
    # plus MethPhaser's: drop calls whose variant allele fraction is below min_vaf
    input:
        vcf=calls + '.vcf.gz',
        tbi=calls + '.vcf.gz.tbi',
        ref=ref_fa
    output:
        vcf=calls + '.filtered_snps.vcf.gz',
        tbi=calls + '.filtered_snps.vcf.gz.tbi'
    params:
        min_vaf=min_vaf,
        max_vaf=1 - min_vaf
    conda:
        'envs/samtools.yaml'
    resources:
        runtime=30,
        mem_mb=4 * 1024
    shell:
        "bcftools view -f PASS -v snps -i 'FORMAT/GQ > 20 && (FORMAT/VAF[0] >= {params.min_vaf} || FORMAT/VAF[0] <= {params.max_vaf} || GT=\"hom\")' {input.vcf} | "
        "bcftools norm -m+ -f {input.ref} -Oz -o {output.vcf}; tabix {output.vcf}"


# ---------------------------------------------------------------- methylation

rule call_methylation_hifi:
    input:
        bam=out + 'alignments/hifi_reads_to_grch38.minimap2.bam'
    output:
        out + 'alignments/hifi_reads_to_grch38.minimap2.methylation.combined.bed.gz'
    params:
        prefix=out + 'alignments/hifi_reads_to_grch38.minimap2.methylation',
        exec=config['aligned_bam_to_cpg_scores_path']
    threads: 32
    resources:
        runtime=120,
        mem_mb=32 * 1024
    shell:
        "{params.exec} --bam {input.bam} --output-prefix {params.prefix} --threads {threads}"

rule call_methylation_ont:
    input:
        bam=out + 'alignments/{seq_tech}_reads_to_grch38.minimap2.bam',
        ref=ref_fa
    output:
        out + 'alignments/{seq_tech}_reads_to_grch38.minimap2.methylation.combined.bed.gz'
    conda:
        'envs/modkit.yaml'
    threads: 32
    resources:
        runtime=120,
        mem_mb=32 * 1024
    wildcard_constraints:
        seq_tech='|'.join(t for t in seq_tech if 'ont' in t) or 'NONE'
    shell:
        "modkit pileup {input.bam} {output} --combine-strands --modified-bases 5mC --cpg "
        "--ref {input.ref} --bgzf -t {threads}"

ruleorder: call_methylation_hifi > call_methylation_ont


# ---------------------------------------------------------------- phasing

def longhap_platform(wildcards):
    return '--ont' if 'ont' in wildcards.seq_tech else '--pacbio'

rule run_whatshap:
    input:
        vcf=calls + '.filtered_snps.vcf.gz',
        tbi=calls + '.filtered_snps.vcf.gz.tbi',
        bam=bam,
        ref=ref_fa
    output:
        temp(out + 'phased/{seq_tech}.chr{chrom}.whatshap_phased_tmp.vcf.gz')
    conda:
        'envs/whatshap.yaml'
    resources:
        runtime=60,
        mem_mb=16 * 1024
    benchmark: out + 'benchmarks/{seq_tech}.chr{chrom}.whatshap.tsv'
    shell:
        "whatshap phase --only-snvs --ignore-read-groups -o {output} --reference={input.ref} "
        "{input.vcf} {input.bam}"

rule normalise_whatshap_ps:
    # PS := position of the block's first phased variant, and unphased records lose
    # their PS -- the same normalisation the main benchmark applies
    input:
        out + 'phased/{seq_tech}.chr{chrom}.whatshap_phased_tmp.vcf.gz'
    output:
        out + 'phased/{seq_tech}.chr{chrom}.whatshap_phased.vcf.gz'
    conda:
        'envs/samtools.yaml'
    resources:
        runtime=30,
        mem_mb=4 * 1024
    shell:
        r"""
        bcftools view {input} | awk '
            BEGIN {{ FS = OFS = "\t" }}
            /^#/ {{ print; next }}
            {{
                n = split($9, fmt, ":"); ps = 0
                for (i = 1; i <= n; i++) if (fmt[i] == "PS") ps = i
                if (ps) {{
                    split($10, g, ":")
                    if (g[1] ~ /\|/) {{
                        if (!(g[ps] in first)) first[g[ps]] = $2
                        g[ps] = first[g[ps]]
                    }} else {{
                        g[ps] = "."
                    }}
                    s = g[1]; for (i = 2; i <= n; i++) s = s ":" g[i]
                    $10 = s
                }}
                print
            }}' | bcftools view -Oz -o {output} -
        """

rule run_longhap:
    input:
        vcf=calls + '.filtered_snps.vcf.gz',
        tbi=calls + '.filtered_snps.vcf.gz.tbi',
        bam=bam,
        ref=ref_fa
    output:
        vcf=out + 'phased/{seq_tech}.chr{chrom}.longhap_phased.vcf.gz',
        blocks=out + 'phased/{seq_tech}.chr{chrom}.longhap_blocks.bed'
    params:
        platform=longhap_platform,
        longhap=longhap_path
    conda:
        'envs/longhap.yaml'
    resources:
        runtime=60,
        mem_mb=16 * 1024
    benchmark: out + 'benchmarks/{seq_tech}.chr{chrom}.longhap.tsv'
    shell:
        "{params.longhap} --vcf {input.vcf} -b {input.bam} -c chr{wildcards.chrom} -r {input.ref} "
        "-o {output.vcf} --output_blocks {output.blocks} {params.platform} --snvs_only --force"

rule run_longhap_meth:
    input:
        vcf=calls + '.filtered_snps.vcf.gz',
        tbi=calls + '.filtered_snps.vcf.gz.tbi',
        bam=bam,
        ref=ref_fa,
        methylation=out + 'alignments/{seq_tech}_reads_to_grch38.minimap2.methylation.combined.bed.gz'
    output:
        vcf=out + 'phased/{seq_tech}.chr{chrom}.longhap_meth_phased.vcf.gz',
        blocks=out + 'phased/{seq_tech}.chr{chrom}.longhap_meth_blocks.bed',
        meth=out + 'phased/{seq_tech}.chr{chrom}.longhap_meth_diff_meth_sites.tab'
    params:
        platform=longhap_platform,
        longhap=longhap_path
    conda:
        'envs/longhap.yaml'
    resources:
        runtime=60,
        mem_mb=16 * 1024
    benchmark: out + 'benchmarks/{seq_tech}.chr{chrom}.longhap_meth.tsv'
    shell:
        "{params.longhap} --vcf {input.vcf} -b {input.bam} -c chr{wildcards.chrom} -r {input.ref} "
        "-o {output.vcf} --output_blocks {output.blocks} -m {input.methylation} "
        "--output_differentially_methylated_sites {output.meth} {params.platform} --snvs_only --force"

rule index_phased_vcf:
    input:
        phased + '.vcf.gz'
    output:
        phased + '.vcf.gz.tbi'
    conda:
        'envs/samtools.yaml'
    resources:
        runtime=10,
        mem_mb=2 * 1024
    shell:
        "tabix -f {input}"

rule run_whatshap_stats:
    input:
        vcf=phased + '.vcf.gz',
        tbi=phased + '.vcf.gz.tbi'
    output:
        gtf=phased + '.stats.gtf',
        tsv=phased + '.stats.tsv',
        blocks=phased + '.blocks.tsv'
    conda:
        'envs/whatshap.yaml'
    resources:
        runtime=20,
        mem_mb=4 * 1024
    shell:
        "whatshap stats --block-list {output.blocks} --gtf={output.gtf} --tsv={output.tsv} {input.vcf}"


# ---------------------------------------------------------------- MethPhaser

rule haplotag:
    input:
        vcf=out + 'phased/{seq_tech}.chr{chrom}.{base}_phased.vcf.gz',
        tbi=out + 'phased/{seq_tech}.chr{chrom}.{base}_phased.vcf.gz.tbi',
        bam=bam,
        ref=ref_fa
    output:
        temp(out + 'alignments/{seq_tech}.chr{chrom}.{base}_haplotagged.bam')
    conda:
        'envs/whatshap.yaml'
    resources:
        runtime=60,
        mem_mb=4 * 1024
    shell:
        "whatshap haplotag -o {output} --reference {input.ref} --regions chr{wildcards.chrom} "
        "--ignore-read-groups --skip-missing-contigs {input.vcf} {input.bam}"

rule primary_methylated_alignments:
    # MethPhaser wants primary alignments that carry a 5mC call
    input:
        out + 'alignments/{seq_tech}.chr{chrom}.{base}_haplotagged.bam'
    output:
        bam=temp(out + 'alignments/{seq_tech}.chr{chrom}.{base}_haplotagged.primary.bam'),
        bai=temp(out + 'alignments/{seq_tech}.chr{chrom}.{base}_haplotagged.primary.bam.bai')
    conda:
        'envs/samtools.yaml'
    resources:
        runtime=4 * 60,
        mem_mb=16 * 1024
    shell:
        "samtools view -F 2304 -h {input} | grep -e ^@ -e \"C+m\" | grep -v -e \"C+m.;\" | "
        "samtools view -b > {output.bam}; samtools index {output.bam}"

rule run_methphaser:
    input:
        bam=out + 'alignments/{seq_tech}.chr{chrom}.{base}_haplotagged.primary.bam',
        bai=out + 'alignments/{seq_tech}.chr{chrom}.{base}_haplotagged.primary.bam.bai',
        ref=ref_fa,
        vcf=out + 'phased/{seq_tech}.chr{chrom}.{base}_phased.vcf.gz',
        gtf=out + 'phased/{seq_tech}.chr{chrom}.{base}_phased.stats.gtf'
    output:
        temp(directory(out + 'methphaser/{seq_tech}.chr{chrom}.{base}/'))
    params:
        methphaser=methphaser_path
    conda:
        'envs/methphaser.yaml'
    resources:
        runtime=14 * 60,
        mem_mb=24 * 1024
    benchmark: out + 'benchmarks/{seq_tech}.chr{chrom}.{base}_and_methphaser.tsv'
    shell:
        "{params.methphaser}meth_phaser_parallel -b {input.bam} -r {input.ref} -vc {input.vcf} "
        "-g {input.gtf} -o {output} -t {threads}"

rule methphaser_post_processing:
    input:
        methphaser=out + 'methphaser/{seq_tech}.chr{chrom}.{base}/',
        bam=out + 'alignments/{seq_tech}.chr{chrom}.{base}_haplotagged.primary.bam',
        bai=out + 'alignments/{seq_tech}.chr{chrom}.{base}_haplotagged.primary.bam.bai',
        vcf=out + 'phased/{seq_tech}.chr{chrom}.{base}_phased.vcf.gz',
        tbi=out + 'phased/{seq_tech}.chr{chrom}.{base}_phased.vcf.gz.tbi'
    output:
        temp(out + 'phased/{seq_tech}.chr{chrom}.{base}_and_methphaser_phased_unsorted.vcf.gz')
    params:
        methphaser=methphaser_path,
        bam_prefix=out + 'methphaser/{seq_tech}.chr{chrom}.{base}.methtagged'
    conda:
        'envs/methphaser.yaml'
    resources:
        runtime=60,
        mem_mb=8 * 1024
    shell:
        "{params.methphaser}meth_phaser_post_processing -ib {input.bam} -if {input.methphaser} "
        "-ov {output} -ob {params.bam_prefix} -vc {input.vcf} -t {threads}; "
        "rm -f {params.bam_prefix}*.bam"

rule sort_methphaser:
    input:
        out + 'phased/{seq_tech}.chr{chrom}.{base}_and_methphaser_phased_unsorted.vcf.gz'
    output:
        out + 'phased/{seq_tech}.chr{chrom}.{base}_and_methphaser_phased.vcf.gz'
    conda:
        'envs/samtools.yaml'
    resources:
        runtime=30,
        mem_mb=4 * 1024
    shell:
        "bcftools sort -Oz -o {output} {input}"


# ---------------------------------------------------------------- evaluation

def evaluation_input(wildcards):
    wc = dict(wildcards.items())
    files = {'vcf': phased.format(**wc) + '.vcf.gz',
             'truth': truth_vcf[wildcards.truth],
             'bed': highconf_bed}
    if wildcards.method in baseline_of:
        files['baseline'] = out + 'phased/{seq_tech}.chr{chrom}.{base}_phased.vcf.gz'.format(
            base=baseline_of[wildcards.method], **wc)
    return files

def region_filter(wildcards, input):
    # -T streams the VCF against the BED; a .bed name is read as 0-based
    return f'| bcftools view -T {input.bed}' if wildcards.regions == 'highconf' else ''

def evaluation_options(wildcards, input, output):
    options = ''
    if 'baseline' in input.keys():
        options = (f'--baseline_vcf <(bcftools norm -m -any {input.baseline} '
                   f'{region_filter(wildcards, input)}) '
                   f'--new_connection_bed {output.new_connection_bed}')
    return options

rule evaluate:
    input:
        unpack(evaluation_input)
    output:
        summary=out + 'evaluation/{seq_tech}.chr{chrom}.{method}.{truth}.{regions}.tsv',
        switch_bed=out + 'evaluation/{seq_tech}.chr{chrom}.{method}.{truth}.{regions}.switch_errors.bed',
        junction_bed=out + 'evaluation/{seq_tech}.chr{chrom}.{method}.{truth}.{regions}.junction_errors.bed',
        new_connection_bed=out + 'evaluation/{seq_tech}.chr{chrom}.{method}.{truth}.{regions}.new_connection_errors.bed'
    params:
        script=evaluate_phasing,
        regions=region_filter,
        options=evaluation_options,
        label='{seq_tech};{method};{truth};{regions};chr{chrom}'
    conda:
        'envs/longhap.yaml'
    resources:
        runtime=15,
        mem_mb=4 * 1024
    shell:
        "{params.script} --vcf <(bcftools norm -m -any {input.vcf} {params.regions}) "
        "--gt_vcf <(bcftools norm -r chr{wildcards.chrom} -m -any {input.truth} {params.regions}) "
        "--summary_tsv {output.summary} --label '{params.label}' "
        "--switch_error_bed {output.switch_bed} --junction_error_bed {output.junction_bed} "
        "{params.options}; "
        # methods without a baseline make no new connections
        "touch {output.new_connection_bed}"


# ---------------------------------------------------------------- summaries

LABEL_FIELDS = ['seq_tech', 'method', 'truth', 'regions', 'chrom']

def read_summary_row(path):
    with open(path) as f:
        header = f.readline().rstrip('\n').split('\t')
        values = f.readline().rstrip('\n').split('\t')
    return dict(zip(header, values))

rule collect_summaries:
    input:
        expand(out + 'evaluation/{seq_tech}.chr{chrom}.{method}.{truth}.{regions}.tsv',
               seq_tech=seq_tech, chrom=autosomes, method=phasing_methods,
               truth=truth_sets, regions=region_sets)
    output:
        per_chrom=out + 'evaluation/summary_per_chromosome.tsv',
        genome=out + 'evaluation/summary_genome_wide.tsv'
    localrule: True
    run:
        rows = [read_summary_row(path) for path in input]
        header = LABEL_FIELDS + list(rows[0].keys())
        with open(output.per_chrom, 'w') as f:
            print(*header, sep='\t', file=f)
            for row in rows:
                labels = row['label'].split(';')
                print(*labels, *(row[k] for k in header[len(LABEL_FIELDS):]), sep='\t', file=f)

        # Counts summed over chromosomes, rates recomputed from the sums -- never
        # averaged per chromosome, which would weight a 10-junction chromosome
        # like a 200-junction one.
        ratios = {'within_switch_rate': ('within_switches', 'within_assessed_pairs'),
                  'chrwide_switch_rate': ('chrwide_switches', 'chrwide_assessed_pairs'),
                  'newconn_rate': ('newconn_errors', 'newconn_assessed'),
                  'newconn_naive_rate': ('newconn_naive_errors', 'newconn_naive_assessed'),
                  # SNVs only -- MethPhaser scores SNVs only
                  'snv_within_switch_rate': ('snv_within_switches', 'snv_within_assessed_pairs'),
                  'snv_chrwide_switch_rate': ('snv_chrwide_switches',
                                              'snv_chrwide_assessed_pairs'),
                  'snv_newconn_rate': ('snv_newconn_errors', 'snv_newconn_assessed')}
        # new connections by the variant types of the two variants carrying the join
        for kind in ('snv_snv', 'snv_nonsnv', 'nonsnv_nonsnv'):
            ratios[f'newconn_{kind}_rate'] = (f'newconn_{kind}_errors', f'newconn_{kind}_assessed')
        counts = sorted({c for pair in ratios.values() for c in pair} |
                        {'newconn_joins_total', 'newconn_not_assessed_no_truth_variant',
                         'newconn_not_assessed_no_truth_frame', 'query_het', 'common_het',
                         'query_blocks'})
        totals = {}
        for row in rows:
            key = tuple(row['label'].split(';')[:4])
            acc = totals.setdefault(key, {c: 0 for c in counts})
            for c in counts:
                if row.get(c, '') != '':
                    acc[c] += int(float(row[c]))
        with open(output.genome, 'w') as f:
            print(*LABEL_FIELDS[:4], *counts, *ratios, sep='\t', file=f)
            for key, acc in sorted(totals.items()):
                rates = [acc[n] / acc[d] if acc[d] else '' for n, d in ratios.values()]
                print(*key, *(acc[c] for c in counts), *rates, sep='\t', file=f)

rule collect_whatshap_stats:
    input:
        expand(out + 'phased/{seq_tech}.chr{chrom}.{method}_phased.stats.tsv',
               seq_tech=seq_tech, chrom=autosomes, method=phasing_methods)
    output:
        out + 'evaluation/whatshap_stats_per_chromosome.tsv'
    localrule: True
    run:
        header = None
        with open(output[0], 'w') as f:
            for path in input:
                # technology names contain dots (ont_r10.4.1_dorado), so no split('.')
                tech, method = re.fullmatch(r'(.+)\.chr\d+\.(.+)_phased\.stats\.tsv',
                                            os.path.basename(path)).groups()
                with open(path) as g:
                    lines = [l.rstrip('\n') for l in g if l.strip()]
                if header is None:
                    header = lines[0]
                    print('seq_tech', 'method', header, sep='\t', file=f)
                for line in lines[1:]:
                    print(tech, method, line, sep='\t', file=f)
