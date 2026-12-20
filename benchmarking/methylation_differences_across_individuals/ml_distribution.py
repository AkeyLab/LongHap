#!/usr/bin/env python3
"""Item 1: distribution of raw 5mC ML values (0-255) per sample.

The same 300 random 100-kb windows on chr1-22 (seed 1) are read in every sample; all primary, MAPQ>=20 reads
starting in a window contribute every CpG 5mC call (MM/ML, C+m). Writes {sample}/longhap_ablation/ml_histogram.tsv
(ML value, count) for each sample.
Usage: ml_distribution.py SAMPLE
"""
import sys, numpy as np, pysam, pandas as pd
BASE = '/scratch/gpfs/AKEY/apfennig/LongHap'
s = sys.argv[1]
fai = pd.read_csv(f'{BASE}/reference/hs1.upper.fa.fai', sep='\t', header=None, usecols=[0, 1], names=['c', 'len'])
fai = fai[fai.c.isin([f'chr{i}' for i in range(1, 23)])]
rng = np.random.default_rng(1)
chroms = rng.choice(fai.c.values, 300, p=fai.len.values / fai.len.sum())
starts = [int(rng.integers(0, fai.set_index('c').len[c] - 100_000)) for c in chroms]
bam = pysam.AlignmentFile(f'{BASE}/{s}/alignments/hifi_reads_to_hs1.minimap2.bam')
h = np.zeros(256, dtype=np.int64)
for c, st in zip(chroms, starts):
    for r in bam.fetch(c, st, st + 100_000):
        if r.is_secondary or r.is_supplementary or r.mapping_quality < 20 or not (st <= r.reference_start < st + 100_000):
            continue
        for (base, strand, code), calls in r.modified_bases.items():
            if base == 'C' and code == 'm':
                for _, q in calls:
                    h[q] += 1
pd.DataFrame({'ml': np.arange(256), 'count': h}).to_csv(f'{BASE}/{s}/longhap_ablation/ml_histogram.tsv', sep='\t', index=False)
print(s, 'calls', h.sum(), 'ML=0 %.2f%%' % (100 * h[0] / h.sum()), 'ML=255 %.2f%%' % (100 * h[255] / h.sum()))
