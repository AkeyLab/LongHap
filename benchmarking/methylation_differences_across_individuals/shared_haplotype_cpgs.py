#!/usr/bin/env python3
"""Extract the CpGs with haplotype-resolved methylation in both haplotypes of every sample.

Input: the phase-aware pb-CpG-tools pileups made from reads haplotagged with the assembly-based
(dipcall) truth (ground_truth_haplotags_population.sbatch):
    {base}/{sample}/alignments/hifi_reads_to_hs1.minimap2.{tag}.hap{1,2}.bed.gz
with tag = haplotagged_ground_truth, except HG002: haplotagged_dipcall_truth (its haplotagged_ground_truth
files were tagged with the Q100 benchmark VCF instead and are not used here).

1. Find the CpGs (chrom, begin) present in hap1 and hap2 of all samples with at least --min_cov reads
   (default 10) in each haplotype.
2. Write, for every sample and haplotype, the pileup rows at those CpGs (same columns and header as the input):
    {base}/{sample}/alignments/hifi_reads_to_hs1.minimap2.{tag}.shared_cpgs.hap{1,2}.bed.gz
3. Write the shared sites and a wide table of the methylation scores:
    {out_dir}/shared_cpgs.bed.gz            chrom, begin, end
    {out_dir}/shared_cpgs.mod_scores.tsv.gz chrom, begin, end, {sample}_hap1, {sample}_hap2, ... (mod_score)
    {out_dir}/shared_cpgs.summary.tsv       CpGs per file before / after the intersection

Usage: shared_haplotype_cpgs.py [--samples S1 S2 ...] [--min_cov N] [--out_dir DIR] [--threads N]
"""
import argparse, gzip, os
from multiprocessing import Pool
import numpy as np
import pandas as pd

BASE = '/scratch/gpfs/AKEY/apfennig/LongHap'
# all samples haplotagged with dipcall calls from their assemblies (HPRC; Q100 for HG002)
SAMPLES = ['HG00609', 'HG00658', 'HG00738', 'HG01099', 'HG02723', 'HG02615', 'HG002']
TAG = {'HG002': 'haplotagged_dipcall_truth'}  # default: haplotagged_ground_truth
HAPS = ['hap1', 'hap2']
CHROMS = [f'chr{c}' for c in list(range(1, 23)) + ['X', 'Y', 'M']]
CHROM_IDX = {c: i for i, c in enumerate(CHROMS)}
COLS = ['chrom', 'begin', 'end', 'mod_score', 'type', 'cov', 'est_mod_count', 'est_unmod_count',
        'discretized_mod_score']


def path(sample, hap, suffix=''):
    tag = TAG.get(sample, 'haplotagged_ground_truth')
    return f'{BASE}/{sample}/alignments/hifi_reads_to_hs1.minimap2.{tag}{suffix}.{hap}.bed.gz'


def read_pileup(f, usecols=None):
    df = pd.read_csv(f, sep='\t', comment='#', header=None, names=COLS, usecols=usecols,
                     dtype={'chrom': str})
    df = df[df.chrom.isin(CHROM_IDX)]
    return df


def site_key(df):
    # one int64 per CpG: chromosome index in the high bits, 0-based start in the low 32 bits
    return (df.chrom.map(CHROM_IDX).to_numpy(np.int64) << 32) | df.begin.to_numpy(np.int64)


def keys_of(args):
    sample, hap, min_cov = args
    df = read_pileup(path(sample, hap), usecols=['chrom', 'begin', 'cov'])
    n = len(df)
    if min_cov:
        df = df[df['cov'] >= min_cov]
    return sample, hap, n, np.unique(site_key(df))


def header_of(f):
    lines = []
    with gzip.open(f, 'rt') as fh:
        for line in fh:
            if not line.startswith('#'):
                break
            lines.append(line)
    return ''.join(lines)


def extract(args):
    sample, hap, shared = args
    f = path(sample, hap)
    df = read_pileup(f)
    k = site_key(df)
    keep = np.isin(k, shared, assume_unique=False)
    df = df[keep].copy()
    df['key'] = k[keep]
    df = df.drop_duplicates('key').sort_values('key')
    out = path(sample, hap, '.shared_cpgs')
    with gzip.open(out, 'wt') as fh:
        fh.write(header_of(f))
        df[COLS].to_csv(fh, sep='\t', header=False, index=False)
    return sample, hap, len(df), df[['key', 'mod_score']].set_index('key')['mod_score'].rename(f'{sample}_{hap}')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--samples', nargs='+', default=SAMPLES)
    ap.add_argument('--min_cov', type=int, default=10,
                    help='minimum coverage per haplotype (pileups were made with --min-coverage 4)')
    ap.add_argument('--out_dir', default=f'{BASE}/population_ablation_summary/shared_haplotype_cpgs')
    ap.add_argument('--threads', type=int, default=8)
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    jobs = [(s, h) for s in a.samples for h in HAPS]
    for s, h in jobs:
        if not os.path.exists(path(s, h)):
            raise SystemExit(f'missing {path(s, h)}')

    with Pool(min(a.threads, len(jobs))) as pool:
        res = pool.map(keys_of, [(s, h, a.min_cov) for s, h in jobs])
    n_in = {(s, h): n for s, h, n, _ in res}
    n_pass = {(s, h): len(k) for s, h, _, k in res}
    shared = res[0][3]
    for _, _, _, k in res[1:]:
        shared = np.intersect1d(shared, k, assume_unique=True)
    print(f'{len(shared):,} CpGs with both haplotypes (coverage >= {a.min_cov}) in all {len(a.samples)} samples')

    with Pool(min(a.threads, len(jobs))) as pool:
        out = pool.map(extract, [(s, h, shared) for s, h in jobs])
    for s, h, n, _ in out:
        assert n == len(shared), (s, h, n, len(shared))

    sites = pd.DataFrame({'chrom': np.array(CHROMS)[shared >> 32], 'begin': shared & 0xFFFFFFFF})
    sites['end'] = sites.begin + 1
    sites.to_csv(f'{a.out_dir}/shared_cpgs.bed.gz', sep='\t', header=False, index=False)
    wide = pd.concat([sc for *_, sc in out], axis=1).loc[shared].reset_index(drop=True)
    pd.concat([sites, wide], axis=1).to_csv(f'{a.out_dir}/shared_cpgs.mod_scores.tsv.gz', sep='\t', index=False)
    pd.DataFrame([dict(sample=s, haplotype=h, cpgs_in_file=n_in[(s, h)],
                       cpgs_passing_min_cov=n_pass[(s, h)], shared_cpgs=len(shared))
                  for s, h in jobs]).to_csv(f'{a.out_dir}/shared_cpgs.summary.tsv', sep='\t', index=False)
    print('per-sample files: ' + ', '.join(path(s, 'hap{1,2}', '.shared_cpgs') for s in a.samples))
    print(f'shared sites, score table and summary: {a.out_dir}/')


if __name__ == '__main__':
    main()
