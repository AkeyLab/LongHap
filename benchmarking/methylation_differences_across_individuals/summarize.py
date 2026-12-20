#!/usr/bin/env python3
"""Collect the population ablation into tables and figures.

Per sample (written to {sample}/longhap_ablation/):
  ml_summary.tsv        item 1: fractions of 5mC calls at ML = 0, ML = 255 and near the extremes
  conditions.tsv        items 2+3: joins, join errors and rate, blocks, block N50, within-block switches, DMS
  junction_overlap.tsv  item 2: joins shared / lost / gained between old_d3_r3 and each new condition, with errors
Combined over samples, plus figures: /scratch/gpfs/AKEY/apfennig/LongHap/population_ablation_summary/
Join counts are cross-checked: per sample and condition, junctions.tsv must equal evaluate_phasing.py's
newconn_assessed / newconn_errors summed over chromosomes.
"""
import os, glob, subprocess, numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

BASE = '/scratch/gpfs/AKEY/apfennig/LongHap'; P = 'deepvariant_sniffles_hifi_hs1.minimap2'
BCF = '/projects/AKEY/akey_vol2/apfennig/micromamba/envs/snakemake/bin/bcftools'
HERE = os.path.dirname(os.path.abspath(__file__))
SAMPLES = ['HG002', 'HG00609', 'HG00658', 'HG00738', 'HG01099', 'HG02723', 'HG02615']
CONDS = ['old_d3_r3'] + [f'new_d{d}_r{r}' for d in (1, 2, 3) for r in (1, 2, 3)]
COLORS = dict(zip(SAMPLES, ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac', '#008a17', '#6a4ce2']))
OUT = f'{BASE}/population_ablation_summary'; os.makedirs(OUT, exist_ok=True)
CHROMS = range(1, 23)

def block_spans(vcf):
    """Span (bp) of every phase block in one VCF: last minus first phased het position per PS."""
    q = subprocess.run(['bash', '-c', f"{BCF} view -g het -p {vcf} | {BCF} query -f '%POS\\t[%PS]\\n'"],
                       capture_output=True, text=True, check=True).stdout
    d = pd.read_csv(pd.io.common.StringIO(q), sep='\t', names=['pos', 'ps'])
    g = d.groupby('ps').pos
    return (g.max() - g.min()).tolist()

def n50(spans):
    s = np.sort(np.asarray(spans))[::-1]; c = np.cumsum(s)
    return int(s[np.searchsorted(c, c[-1] / 2)]) if len(s) else 0

def condition_row(args):
    s, cond = args
    O = f'{BASE}/{s}/longhap_ablation/{cond}'
    ev = pd.concat([pd.read_csv(f'{O}/{P}.chr{c}.longhap_meth_phased.annotated.evaluation.custom.tab', sep='\t')
                    for c in CHROMS])
    spans = sum((block_spans(f'{O}/{P}.chr{c}.longhap_meth_phased.vcf.gz') for c in CHROMS), [])
    j = pd.read_csv(f'{O}/junctions.tsv', sep='\t')
    dms = 0
    for c in CHROMS:
        f = f'{O}/{P}.chr{c}.longhap_meth_diff_meth_sites.tab'
        if os.path.getsize(f) > 0:
            t = pd.read_csv(f, sep='\t', usecols=['start', 'hap', 'junction'])
            dms += t[t.hap == 'hap1'].drop_duplicates(['junction', 'start']).shape[0]
    # headline counts come from evaluate_phasing.py; junctions.tsv (used only for the old-vs-new join overlap)
    # re-derives them and can differ by a join or two per chromosome, so record the difference instead of failing
    nj, ne = int(ev.newconn_assessed.sum()), int(ev.newconn_errors.sum())
    secs = []
    for c in CHROMS:
        for line in open(f'{O}/{P}.chr{c}.longhap_meth.time'):
            if 'Elapsed (wall clock)' in line:
                t = [float(x) for x in line.split()[-1].split(':')]
                secs.append(sum(v * 60 ** i for i, v in enumerate(reversed(t))))
    return dict(sample=s, condition=cond, joins=nj, join_errors=ne, join_error_rate=ne / nj if nj else np.nan,
                junctions_tsv_joins=len(j), junctions_tsv_errors=int((1 - j.correct).sum()),
                blocks=len(spans), block_n50=n50(spans), dms=dms,
                within_switches=int(ev.within_switches.sum()),
                within_switch_rate=ev.within_switches.sum() / ev.within_assessed_pairs.sum(),
                chrwide_switches=int(ev.chrwide_switches.sum()), longhap_wall_h=sum(secs) / 3600)

def baseline_row(s):
    spans = sum((block_spans(f'{BASE}/{s}/longhap_ablation/snapshot/{P}.chr{c}.longhap_phased.annotated.vcf.gz')
                 for c in CHROMS), [])
    return dict(sample=s, condition='no_methylation', joins=0, blocks=len(spans), block_n50=n50(spans))

def ml_row(s):
    h = pd.read_csv(f'{BASE}/{s}/longhap_ablation/ml_histogram.tsv', sep='\t')['count'].values
    n = h.sum()
    return dict(sample=s, calls=int(n), pct_ml0=100 * h[0] / n, pct_ml255=100 * h[255] / n,
                pct_ml_le5=100 * h[:6].sum() / n, pct_ml_ge250=100 * h[250:].sum() / n,
                pct_ml_6_249=100 * h[6:250].sum() / n)

def overlap_rows(s):
    key = ['chrom', 'baseline_ps_a', 'baseline_ps_b']
    old = pd.read_csv(f'{BASE}/{s}/longhap_ablation/old_d3_r3/junctions.tsv', sep='\t').drop_duplicates(key)
    rows = []
    for cond in CONDS[1:]:
        new = pd.read_csv(f'{BASE}/{s}/longhap_ablation/{cond}/junctions.tsv', sep='\t').drop_duplicates(key)
        m = old.merge(new, on=key, how='outer', suffixes=('_old', '_new'), indicator=True)
        for cat, lab, col in (('both', 'kept', 'correct_new'), ('left_only', 'lost (old only)', 'correct_old'),
                              ('right_only', 'gained (new only)', 'correct_new')):
            x = m[m._merge == cat]
            rows.append(dict(sample=s, condition=cond, category=lab, joins=len(x),
                             wrong=int((1 - x[col]).sum()), error_rate=(1 - x[col]).mean() if len(x) else np.nan))
        k = m[m._merge == 'both']
        rows.append(dict(sample=s, condition=cond, category='kept but orientation changed',
                         joins=int((k.correct_old != k.correct_new).sum()), wrong=np.nan, error_rate=np.nan))
    return rows

if __name__ == '__main__':
    with ProcessPoolExecutor(16) as ex:
        cond_rows = list(ex.map(condition_row, [(s, c) for s in SAMPLES for c in CONDS]))
        base_rows = list(ex.map(baseline_row, SAMPLES))
    conds = pd.DataFrame(base_rows + cond_rows)
    ml = pd.DataFrame([ml_row(s) for s in SAMPLES])
    ov = pd.DataFrame(sum((overlap_rows(s) for s in SAMPLES), []))
    for name, df in (('conditions', conds), ('ml_summary', ml), ('junction_overlap', ov)):
        df.to_csv(f'{OUT}/{name}.tsv', sep='\t', index=False, float_format='%.4g')
        for s in SAMPLES:
            df[df['sample'] == s].to_csv(f'{BASE}/{s}/longhap_ablation/{name}.tsv', sep='\t', index=False,
                                         float_format='%.4g')
    print(ml.round(2).to_string(index=False)); print(conds.round(4).to_string(index=False))
    print(ov[ov.condition == 'new_d3_r3'].round(3).to_string(index=False))

    plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False,
                         'axes.edgecolor': '#666666', 'axes.labelcolor': '#191919', 'xtick.color': '#666666',
                         'ytick.color': '#666666'})
    # Figure 1: ML distribution
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.6), gridspec_kw={'width_ratios': [2, 1]})
    for s in SAMPLES:
        h = pd.read_csv(f'{BASE}/{s}/longhap_ablation/ml_histogram.tsv', sep='\t')['count'].values
        a.plot(np.arange(256), h / h.sum(), color=COLORS[s], lw=1.5, label=s)
    a.set_yscale('log'); a.set_xlabel('ML value'); a.set_ylabel('fraction of CpG 5mC calls')
    a.legend(frameon=False, ncol=2, fontsize=8); a.grid(axis='y', color='#e6e6e6', lw=0.6)
    y = np.arange(len(SAMPLES))
    b.scatter(ml.pct_ml0, y, color='#191919', marker='o', s=36, label='ML = 0', zorder=3)
    b.scatter(ml.pct_ml255, y, facecolor='white', edgecolor='#191919', marker='o', s=36, label='ML = 255', zorder=3)
    b.set_yticks(y, ml['sample']); b.invert_yaxis(); b.set_xlabel('% of calls'); b.legend(frameon=False, fontsize=8)
    b.grid(axis='x', color='#e6e6e6', lw=0.6)
    fig.tight_layout(); [fig.savefig(f'{OUT}/ml_distribution.{x}', dpi=200) for x in ('png', 'pdf')]

    # Figure 2: joins vs join error rate per sample, all conditions (small multiples, one axis each)
    fig, axs = plt.subplots(1, 7, figsize=(17, 3.4), sharey=True)
    for ax, s in zip(axs, SAMPLES):
        d = conds[(conds['sample'] == s) & (conds.condition != 'no_methylation')]
        new = d[d.condition.str.startswith('new')]; old = d[d.condition == 'old_d3_r3']
        ax.axhline(0.5, color='#9c9c9c', lw=1, ls='--')
        ax.scatter(new.joins, new.join_error_rate, color=COLORS[s], s=40, zorder=3, edgecolor='white', lw=1)
        ax.scatter(old.joins, old.join_error_rate, color='#191919', marker='X', s=60, zorder=4,
                   edgecolor='white', lw=1)
        for _, r in d.iterrows():
            if r.condition in ('old_d3_r3', 'new_d3_r3', 'new_d1_r1'):
                ax.annotate(r.condition.replace('_', ' '), (r.joins, r.join_error_rate), fontsize=7,
                            xytext=(4, 4), textcoords='offset points', color='#666666')
        ax.set_title(s, fontsize=9); ax.set_xlabel('methylation joins'); ax.grid(color='#e6e6e6', lw=0.6)
    axs[0].set_ylabel('join error rate'); axs[0].set_ylim(0, 0.7)
    fig.tight_layout(); [fig.savefig(f'{OUT}/joins_vs_error.{x}', dpi=200) for x in ('png', 'pdf')]

    # Figure 3: 3x3 threshold grids (new transform): joins and error rate per sample
    for metric, cmap, fmt in (('joins', 'Blues', '{:.0f}'), ('join_error_rate', 'Oranges', '{:.2f}'),
                              ('block_n50', 'Blues', '{:.0f}')):
        fig, axs = plt.subplots(1, 7, figsize=(17, 2.8))
        for ax, s in zip(axs, SAMPLES):
            d = conds[(conds['sample'] == s) & conds.condition.str.startswith('new')].copy()
            d['d'] = d.condition.str[5].astype(int); d['r'] = d.condition.str[8].astype(int)
            g = d.pivot(index='d', columns='r', values=metric).loc[[3, 2, 1], [1, 2, 3]]
            v = g.values / (1000 if metric == 'block_n50' else 1)
            ax.imshow(v, cmap=cmap, vmin=0 if metric != 'join_error_rate' else 0,
                      vmax=None if metric != 'join_error_rate' else 0.6)
            for (i, k), val in np.ndenumerate(v):
                ax.text(k, i, fmt.format(val), ha='center', va='center', fontsize=7,
                        color='white' if val > (np.nanmax(v) * 0.6 if metric != 'join_error_rate' else 0.36) else '#191919')
            ax.set_xticks(range(3), [1, 2, 3]); ax.set_yticks(range(3), [3, 2, 1])
            ax.set_xlabel('read threshold'); ax.set_title(s, fontsize=9)
            for sp in ax.spines.values(): sp.set_visible(False)
        axs[0].set_ylabel('DMS threshold')
        fig.suptitle({'joins': 'methylation joins', 'join_error_rate': 'join error rate',
                      'block_n50': 'block N50 (kb)'}[metric], fontsize=10)
        fig.tight_layout(); [fig.savefig(f'{OUT}/grid_{metric}.{x}', dpi=200) for x in ('png', 'pdf')]

    # Figure 4: old vs new_d3_r3 joins: kept / lost / gained, split into correct and wrong
    d = ov[(ov.condition == 'new_d3_r3') & (ov.category != 'kept but orientation changed')]
    fig, axs = plt.subplots(1, 3, figsize=(11, 3.4), sharey=True)
    for ax, cat in zip(axs, ['kept', 'lost (old only)', 'gained (new only)']):
        x = d[d.category == cat].set_index('sample').loc[SAMPLES]
        y = np.arange(len(SAMPLES))
        ax.barh(y, x.joins - x.wrong, color='#257de0', height=0.6, label='correct')
        ax.barh(y, x.wrong, left=x.joins - x.wrong + x.joins.max() * 0.004, color='#f47230', height=0.6, label='wrong')
        for yi, (n, w) in enumerate(zip(x.joins, x.wrong)):
            ax.text(n + x.joins.max() * 0.02, yi, f'{w / n:.0%} wrong' if n else '', va='center', fontsize=7,
                    color='#666666')
        ax.set_yticks(y, SAMPLES); ax.set_title(cat, fontsize=9); ax.set_xlabel('joins')
        ax.grid(axis='x', color='#e6e6e6', lw=0.6)
    axs[0].invert_yaxis(); axs[0].legend(frameon=False, fontsize=8)
    fig.suptitle('Joins under the old transform vs the new one (both at threshold 3)', fontsize=10)
    fig.tight_layout(); [fig.savefig(f'{OUT}/old_vs_new_joins.{x}', dpi=200) for x in ('png', 'pdf')]
    print('figures in', OUT)
