#!/usr/bin/env python3
"""Summary figure of stages 2-4 of the annotation upgrade.

(a) stage 2: read shares by class in the peaks overlapping the manuscript's bins denser than the mitogenome,
    bins (manuscript) against peaks (stage 2)
(b) stage 3: 45S rDNA depth relative to the mitogenome by segment, against the range in the manuscript
(c) stage 4: share of sampled fish reads by class, clusters (two replicate samples) against the feature library
    of stage 3
usage: stages234_report.py ANNOT_V2_DIR OUT.png [ABOVE_MITO_SUMMARY.tsv]
  with the summary table, (a) shows the bin read shares of that table (e.g. after corrections) instead of those
  recorded in stage 2
"""
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))                 # working copy: scripts/
sys.path.insert(0, os.path.join(HERE, '..', '..', 'figures'))   # repository: figures/
import species_data as sd  # noqa: E402

CODES = ['CC', 'CI', 'MP', 'JY', 'PP']
CLASSES = ['rDNA45', 'rDNA5S', 'satellite', 'smallRNA', 'TE', 'protein', 'repeat_unclassified', 'none']
COL = {'rDNA45': '#0072B2', 'rDNA5S': '#56B4E9', 'satellite': '#E69F00', 'smallRNA': '#009E73', 'TE': '#CC79A7', 'protein': '#D55E00',
       'repeat_unclassified': '#8c6d8c', 'none': '#bdbdbd'}
LABEL = {'rDNA45': '45S rDNA', 'rDNA5S': '5S rDNA', 'satellite': 'Satellite DNA', 'smallRNA': 'tRNA / snRNA gene',
         'TE': 'Transposable element', 'protein': 'Protein-coding gene',
         'repeat_unclassified': 'Unclassified repeat', 'none': 'No annotation'}
MS_XMITO = {'CC': (15, 19), 'CI': (1.1, 1.3), 'MP': (2.2, 3.2), 'JY': (3.5, 3.9), 'PP': (25, 29)}


def main():
    a2, out = sys.argv[1:3]
    bins = pd.read_csv(sys.argv[3], sep='\t', header=[0, 1], index_col=0)['read_share_pct'] if len(sys.argv) > 3 else None
    sd.style(plt)
    fig = plt.figure(figsize=(7.0, 3.35))
    ax = fig.add_axes([0.145, 0.25, 0.25, 0.52])
    bx = fig.add_axes([0.535, 0.25, 0.17, 0.52])
    cx = fig.add_axes([0.80, 0.25, 0.185, 0.52])
    # (a)
    d = pd.read_csv(f'{a2}/stage2/D_same_regions_stage2.tsv', sep='\t')
    y, ticks = 0, []
    for c in CODES[::-1]:
        for kind, yy in (('stage2', y), ('manuscript', y + 0.42)):
            left = 0
            for k in CLASSES:
                r = d[(d['sample'] == c) & (d['class'] == k)]
                v = float(r[kind].iloc[0]) if len(r) else 0.0
                if kind == 'manuscript' and bins is not None:
                    v = float(bins.loc[c, k]) if k in bins.columns else 0.0
                ax.barh(yy, v, left=left, height=0.36, color=COL[k], lw=0)
                left += v
            ax.text(101, yy, 'peaks' if kind == 'stage2' else 'bins', fontsize=7, va='center', color=sd.MUTED)
        ticks.append(y + 0.21); y += 1.25
    ax.set_yticks(ticks); ax.set_yticklabels([sd.NAME[c] for c in CODES[::-1]]); ax.tick_params(axis='y', length=0)
    ax.spines['left'].set_visible(False); ax.set_xlim(0, 100)
    ax.set_xlabel('Reads in regions denser than\nthe mitogenome (%)')
    ax.set_title('Coverage peaks', fontsize=7.5, loc='left')
    # (b)
    r = pd.read_csv(f'{a2}/stage3/stage3_rdna45.tsv', sep='\t')
    for i, c in enumerate(CODES):
        lo, hi = MS_XMITO[c]
        bx.add_patch(plt.Rectangle((i - 0.3, lo), 0.6, hi - lo, color='#e5e5e5', lw=0, zorder=0))
        for seg, m in (('18S', 'o'), ('28S', 's'), ('IGS', '^')):
            v = r[(r['sample'] == c) & (r.segment == seg)].x_mito
            if len(v) and not (c == 'CI' and seg == 'IGS'):
                bx.scatter(i, float(v.iloc[0]), marker=m, s=14, color=sd.COLOUR[c], edgecolor='white', lw=0.3, zorder=3)
    bx.set_yscale('log'); bx.set_xticks(range(5)); bx.set_xticklabels([sd.NAME[c] for c in CODES], fontsize=7, rotation=40, ha='right', rotation_mode='anchor')
    bx.set_ylabel('45S rDNA depth / mitogenome depth')
    bx.set_title('Feature library', fontsize=7.5, loc='left')
    bx.legend(handles=[plt.Line2D([], [], marker=m, ls='', color='#555', ms=3.5) for m in 'os^'] +
              [plt.Rectangle((0, 0), 1, 1, color='#e5e5e5')], labels=['18S', '28S', 'IGS', 'Section 3.8 range'],
              frameon=False, fontsize=7, loc='upper center', bbox_to_anchor=(0.56, 1.0), handletextpad=0.3, handlelength=1.0, borderaxespad=0.1)
    # (c)
    lim = (1e-4, 0.1)
    for c in ('CC', 'JY', 'PP'):
        t = pd.read_csv(f'{a2}/stage4/{c}/class_shares.tsv', sep='\t'); t = t.set_index(t.columns[0])
        for k in ['rDNA45', 'rDNA5S', 'satellite', 'smallRNA']:
            if k in t.index and t.loc[k, 'stage3'] > 0:
                for rep in ('rep1', 'rep2'):
                    cx.scatter(t.loc[k, 'stage3'], max(t.loc[k, rep], lim[0]), s=13, color=COL[k], marker=sd.MARKER[c],
                               edgecolor='white', lw=0.3, zorder=3)
    xx = np.array(lim)
    cx.plot(xx, xx, color=sd.MUTED, lw=0.5); cx.fill_between(xx, xx / 2, xx * 2, color='#eeeeee', lw=0, zorder=0)
    cx.set_xscale('log'); cx.set_yscale('log'); cx.set_xlim(lim); cx.set_ylim(lim)
    cx.set_xlabel('Share of fish reads,\nfeature library'); cx.set_ylabel('Share of sampled reads,\nclusters')
    cx.set_title('Reference-free clusters', fontsize=7.5, loc='left')
    cx.legend(handles=[plt.Line2D([], [], marker=sd.MARKER[c], ls='', color='#555', ms=3.5) for c in ('CC', 'JY', 'PP')],
              labels=[sd.NAME[c] for c in ('CC', 'JY', 'PP')], frameon=False, fontsize=7, loc='lower right', handletextpad=0.3, borderaxespad=0.2)
    for x, l in ((0.01, 'a'), (0.43, 'b'), (0.715, 'c')):
        fig.text(x, 0.80, l, fontsize=10, fontweight='bold')
    fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=COL[k]) for k in CLASSES], labels=[LABEL[k] for k in CLASSES],
               loc='upper center', ncol=4, frameon=False, fontsize=7, handlelength=1, columnspacing=1.6, bbox_to_anchor=(0.5, 1.0))
    sd.save(fig, out)


if __name__ == '__main__':
    main()
