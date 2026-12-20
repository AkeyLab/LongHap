#!/usr/bin/env python3
"""Summarize the CpG-coverage ablation (LLR thresholds fixed at 3).

Conditions: minimum pooled pb-CpG-tools coverage for a candidate DMS of 10 (new_d3_r3, the longhap.py
default), 8, 6 and 4 (new_d3_r3_c8/_c6/_c4). Reuses summarize.py's per-condition metrics.
Writes coverage_conditions.tsv and coverage_joins_vs_error.{png,pdf} to population_ablation_summary/,
and prints, per sample, how many joins each lower coverage adds over coverage 10 and how many of those
extra joins are wrong.
"""
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # run with python -I
from concurrent.futures import ProcessPoolExecutor
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from summarize import SAMPLES, COLORS, OUT, condition_row, baseline_row

COV = {10: 'new_d3_r3', 8: 'new_d3_r3_c8', 6: 'new_d3_r3_c6', 4: 'new_d3_r3_c4'}

if __name__ == '__main__':
    with ProcessPoolExecutor(16) as ex:
        rows = list(ex.map(condition_row, [(s, c) for s in SAMPLES for c in COV.values()]))
        base = list(ex.map(baseline_row, SAMPLES))
    d = pd.DataFrame(rows)
    d['min_cpg_coverage'] = d.condition.map({v: k for k, v in COV.items()})
    d = d.merge(pd.DataFrame(base)[['sample', 'block_n50']].rename(columns={'block_n50': 'n50_no_methylation'}),
                on='sample')
    ref = d[d.min_cpg_coverage == 10].set_index('sample')
    d['extra_joins'] = d.joins - d['sample'].map(ref.joins)
    d['extra_join_errors'] = d.join_errors - d['sample'].map(ref.join_errors)
    d['extra_join_error_rate'] = np.where(d.extra_joins > 0, d.extra_join_errors / d.extra_joins.clip(lower=1), np.nan)
    d['n50_vs_cov10'] = d.block_n50 / d['sample'].map(ref.block_n50) - 1
    d = d.sort_values(['sample', 'min_cpg_coverage'], ascending=[True, False])
    d.to_csv(f'{OUT}/coverage_conditions.tsv', sep='\t', index=False)
    cols = ['sample', 'min_cpg_coverage', 'joins', 'join_error_rate', 'extra_joins', 'extra_join_error_rate',
            'block_n50', 'n50_vs_cov10', 'within_switches', 'chrwide_switches']
    print(d[cols].round(3).to_string(index=False))

    # joins vs join error rate per sample, one point per coverage (small multiples, one axis each)
    fig, axes = plt.subplots(1, len(SAMPLES), figsize=(2.6 * len(SAMPLES), 2.9), sharey=True)
    for ax, s in zip(axes, SAMPLES):
        x = d[d['sample'] == s].sort_values('min_cpg_coverage')
        ax.plot(x.joins, x.join_error_rate, color=COLORS[s], lw=2, zorder=2)
        ax.scatter(x.joins, x.join_error_rate, color=COLORS[s], s=40, zorder=3, edgecolor='white', lw=1)
        for _, r in x.iterrows():
            ax.annotate(f'{r.min_cpg_coverage:.0f}x', (r.joins, r.join_error_rate), fontsize=7,
                        xytext=(4, 4), textcoords='offset points', color='#5c5c5c')
        ax.axhline(0.5, color='#8c8c8c', lw=1, ls='--', zorder=1)
        ax.set_title(s, fontsize=9); ax.set_xlabel('methylation joins', fontsize=8)
        ax.set_ylim(0, 0.7); ax.tick_params(labelsize=7); ax.grid(color='#ececec', lw=0.8); ax.set_axisbelow(True)
        for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
    axes[0].set_ylabel('join error rate', fontsize=8)
    fig.suptitle('Minimum CpG coverage for candidate DMS (LLR thresholds 3); dashed line = coin flip', fontsize=9)
    fig.tight_layout()
    for ext in ('png', 'pdf'):
        fig.savefig(f'{OUT}/coverage_joins_vs_error.{ext}', dpi=200)
    print(f'figures in {OUT}')
