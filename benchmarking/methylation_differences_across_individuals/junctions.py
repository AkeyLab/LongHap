#!/usr/bin/env python3
"""List every block join a methylation run made, with whether it is correct against the truth.

A join = two consecutive variants of one query (longhap_meth) block that sit in different no-methylation
baseline blocks. Its identity is the pair of baseline blocks (chrom, PS_a, PS_b), which is the same in every
condition, so joins can be matched across conditions. Correct = the query puts the two variants in the same
relative phase as the dipcall truth. Uses the same variant set as evaluate.sh: normalized, shared phased sites,
biallelic records with identical REF/ALT in query, baseline and truth; positions occurring twice are dropped.
Mirrors evaluate_phasing.py's new-connection scan; per-chromosome totals are checked against it in summarize.py.
Usage: junctions.py SAMPLE CONDITION  -> {sample}/longhap_ablation/{cond}/junctions.tsv
"""
import sys, subprocess, collections, pandas as pd
BASE = '/scratch/gpfs/AKEY/apfennig/LongHap'; P = 'deepvariant_sniffles_hifi_hs1.minimap2'
BCF = '/projects/AKEY/akey_vol2/apfennig/micromamba/envs/snakemake/bin/bcftools'
s, cond = sys.argv[1], sys.argv[2]
S = f'{BASE}/{s}/longhap_ablation/snapshot'; O = f'{BASE}/{s}/longhap_ablation/{cond}'

def load(cmd):
    out = subprocess.run(['bash', '-c', cmd], capture_output=True, text=True, check=True).stdout
    rec, seen = {}, collections.Counter()
    for line in out.splitlines():
        pos, ref, alt, gt, ps = line.split('\t')
        seen[pos] += 1
        if '|' not in gt or '.' in gt: continue
        a = gt.split('|')
        if sorted(a) != ['0', '1']: continue
        rec[int(pos)] = (ref, alt, int(a[0]), ps)
    return {p: v for p, v in rec.items() if seen[str(p)] == 1}

rows = []
CHROMS = [int(x) for x in sys.argv[3].split(",")] if len(sys.argv) > 3 else range(1, 23)
for c in CHROMS:
    shared = f'{O}/shared_phased_sites_chr{c}.tab'
    fmt = "%POS\\t%REF\\t%ALT\\t[%GT]\\t[%PS]\\n"
    q = load(f"{BCF} norm -m -any {O}/{P}.chr{c}.longhap_meth_phased.annotated.vcf.gz 2>/dev/null | {BCF} view -T <(sort -k2n {shared}) | {BCF} query -f '{fmt}'")
    b = load(f"{BCF} norm -m -any {S}/{P}.chr{c}.longhap_phased.annotated.vcf.gz 2>/dev/null | {BCF} view -T <(sort -k2n {shared}) | {BCF} query -f '{fmt}'")
    t = load(f"{BCF} norm -r chr{c} -m -any {BASE}/{s}/dipcall/asm.dip.vcf.gz 2>/dev/null | {BCF} query -f '%POS\\t%REF\\t%ALT\\t[%GT]\\t.\\n'")
    common = sorted(p for p in q if p in b and p in t and q[p][:2] == b[p][:2] == t[p][:2])
    chains = collections.defaultdict(list)
    for p in common:
        chains[q[p][3]].append(p)
    for ps, chain in chains.items():
        for p0, p1 in zip(chain, chain[1:]):
            if b[p0][3] == b[p1][3]:
                continue
            agree0 = q[p0][2] == t[p0][2]; agree1 = q[p1][2] == t[p1][2]
            rows.append((f'chr{c}', b[p0][3], b[p1][3], p0, p1, int(agree0 == agree1)))
pd.DataFrame(rows, columns=['chrom', 'baseline_ps_a', 'baseline_ps_b', 'pos_a', 'pos_b', 'correct']).to_csv(
    f'{O}/junctions.tsv', sep='\t', index=False)
print(s, cond, 'joins', len(rows), 'wrong', sum(1 - r[-1] for r in rows))
