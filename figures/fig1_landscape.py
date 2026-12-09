#!/usr/bin/env python3
"""Figure 1: eDNA read density along the chromosomes of the five species.

One row per library (the five species of Figures 2-4, the gibel carp library on its own assembly and zebrafish
tank water), two strips. Upper strip: the nuclear 1-kb bins at or above the hotspot threshold
(HOT times the mean nuclear bin); bins denser than the mean of the mitogenome are coloured by function
(above_mito_function.tsv), the others are grey. The mitogenome mean is the dashed line and its own bins
are drawn at the right end.
Lower strip: mean read density of WIN-bp windows relative to the mean nuclear
density (logarithmic axis, clipped at TLIM), which shows the background on which the hotspots stand; for zebrafish the same windows in skin tissue are drawn
as a line (zebrafish_windows_1Mb.tsv).

usage: fig1_landscape.py above_mito_function.tsv zebrafish_windows_1Mb.tsv OUT.png
"""
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

import species_data as sd

HOT, YMIN, YMAX = 50, 20, 9000
WIN, MINBINS = 1_000_000, 500          # window of the background track; shorter last windows are dropped
TLIM = (0.25, 4)
GREYS = ('#8e949c', '#bfc4ca')
FUNC = [('rDNA45', '45S rDNA', '#0072B2'), ('rDNA5S', '5S rDNA', '#56B4E9'), ('satellite', 'Satellite DNA', '#E69F00'),
        ('smallRNA', 'tRNA / snRNA gene', '#009E73'), ('TE', 'Transposable element', '#CC79A7'),
        ('protein', 'Protein-coding gene', '#D55E00'), ('none', 'No annotation', '#6b6b6b')]
FMK = {'rDNA45': 'o', 'rDNA5S': 's', 'satellite': '^', 'smallRNA': 'D', 'TE': 'v', 'protein': 'P', 'none': 'X'}
MITO = '#1a1a1a'
SKIN = '#D55E00'
ROWS = sd.SPECIES


def main():
    func = pd.read_csv(sys.argv[1], sep='\t')
    skin = pd.read_csv(sys.argv[2], sep='\t')
    out = sys.argv[3]
    sd.style(plt)
    fig = plt.figure(figsize=(7.0, 9.4))
    outer = fig.add_gridspec(len(ROWS), 1, hspace=0.42, left=0.085, right=0.985, top=0.935, bottom=0.04)
    for r, (code, name, _latin, col, _) in enumerate(ROWS):
        if sd._published(code) is None and code in ('GC', 'ZF'):
            continue          # library not exported yet (30_export_bin_counts.py)
        b = sd.load_bins(code)
        nuc = b[b.type == 'chromosome'].reset_index(drop=True)
        mt = b[b.type == 'mito']
        mean_nuc, mito_fold = b.attrs['mean_nuclear'], mt.fold.mean()
        info = nuc.groupby('id', sort=False).agg(label=('label', 'first'), length=('end', 'max')).reset_index()
        info['off'] = info.length.cumsum().shift(fill_value=0)
        total = info.length.sum()
        off = nuc.id.map(info.set_index('id').off).values
        nuc['x'] = (nuc.start.values + 500 + off) / total
        inner = outer[r].subgridspec(2, 1, height_ratios=[1.75, 1], hspace=0.08)
        ax, tr = fig.add_subplot(inner[0]), fig.add_subplot(inner[1])

        # upper strip: hotspot bins
        f = func[func['sample'] == code].merge(nuc[['id', 'start', 'x', 'fold']], on=['id', 'start'])
        hot = nuc[(nuc.fold >= HOT)]
        grey = hot.merge(f[['id', 'start']], on=['id', 'start'], how='left', indicator=True)
        grey = grey[grey._merge == 'left_only']
        ax.scatter(grey.x, grey.fold, s=3.5, color='#9aa0a8', lw=0, zorder=3, rasterized=True)
        for k, _, c in FUNC[::-1]:
            g = f[f.func == k]
            ax.scatter(g.x, g.fold, s=8.5, marker=FMK[k], color=c, lw=0.25, edgecolor='white', zorder=4)
        ax.axhline(mito_fold, color=MITO, lw=0.5, ls=(0, (4, 2)), zorder=2)
        ax.axhline(HOT, color='#9aa0a8', lw=0.4, ls=(0, (1, 2)), zorder=1)
        ax.scatter(np.full(len(mt), 1.022), np.clip(mt.fold, YMIN, None), s=7, marker='d', color=MITO, lw=0.25, edgecolor='white',
                   zorder=5, clip_on=False)
        near = f.x.values[f.fold.values < mito_fold * 4]
        cand = np.linspace(0.12, 0.9, 157)
        xl = cand[np.argmax([np.abs(near - c).min() for c in cand])] if len(near) else 0.5
        low = mito_fold < 2 * HOT     # near the lower edge: put the label above the line
        ax.text(xl, mito_fold * 1.13 if low else mito_fold / 1.13, ' mitogenome %d× ' % round(mito_fold), fontsize=7, color=MITO,
                va='bottom' if low else 'top', ha='center',
                transform=ax.get_yaxis_transform(), zorder=6, bbox=dict(fc='white', ec='none', pad=0.4, alpha=0.85))
        ax.set_yscale('log'); ax.set_ylim(YMIN, YMAX); ax.set_xlim(0, 1.035)
        ax.set_yticks([50, 1000]); ax.set_yticklabels(['50', '1,000']); ax.minorticks_off()
        ax.spines['bottom'].set_visible(False); ax.tick_params(axis='x', bottom=False, labelbottom=False)
        ax.text(0.0, 1.05, name, transform=ax.transAxes, fontsize=8.5, fontweight='bold', color=sd.INK, va='bottom')

        # lower strip: windows
        w = nuc.assign(w=nuc.start // WIN).groupby(['id', 'w'], sort=False).agg(reads=('reads', 'sum'), n=('reads', 'size')).reset_index()
        w = w[w.n >= MINBINS]
        w['v'] = w.reads / w.n / mean_nuc
        for k, (cid, o) in enumerate(zip(info.id, info.off)):
            g = w[w.id == cid]
            if not len(g):
                continue
            xs = np.r_[(g.w.values * WIN + o), (g.w.values[-1] + 1) * WIN + o] / total
            tr.stairs(np.clip(g.v.values, *TLIM), xs, baseline=1, fill=True, color=GREYS[k % 2], lw=0, zorder=2)
            over = g[g.v > TLIM[1]]
            tr.scatter((over.w * WIN + WIN / 2 + o) / total, np.full(len(over), TLIM[1]), marker='^', s=7, color=sd.INK, lw=0,
                       zorder=4, clip_on=False)
        if code == 'ZF':      # the same windows in skin tissue
            sk = skin[skin.bins >= MINBINS].merge(info[['id', 'off']], on='id')
            for cid, g in sk.groupby('id', sort=False):
                tr.plot((g.w * WIN + WIN / 2 + g.off) / total, np.clip(g.fold_S, *TLIM), color=SKIN, lw=0.45, zorder=1.5)
        tr.axhline(1, color=sd.INK, lw=0.4, zorder=3)
        tr.set_yscale('log'); tr.set_ylim(*TLIM); tr.set_xlim(0, 1.035)
        tr.set_yticks([0.5, 1, 2]); tr.set_yticklabels(['0.5', '', '2']); tr.minorticks_off()
        tr.spines['bottom'].set_visible(False); tr.tick_params(axis='x', length=0)
        mid = (info.off + info.length / 2) / total
        lab = [(m, l) for k, (m, l) in enumerate(zip(mid, info.label)) if k == 0 or (k + 1) % 5 == 0]
        tr.set_xticks([m for m, _ in lab] + [1.022]); tr.set_xticklabels([l for _, l in lab] + ['MT'], fontsize=7, color=sd.MUTED)
        bar = 100e6 / total      # each row has its own x scale (genome length), so each gets a bar; labelled once
        ax.plot([0.012, 0.012 + bar], [YMAX * 0.55] * 2, color=sd.INK, lw=0.8, solid_capstyle='butt')
        if r == 0:
            ax.text(0.012 + bar + 0.006, YMAX * 0.55, '100 Mb', fontsize=7, ha='left', va='center', color=sd.INK)
        if r == 3:
            fig.text(0.012, 0.5, 'Read density (× mean nuclear density)',
                     rotation=90, va='center', ha='left', fontsize=7.5, color=sd.INK)
        if r == len(ROWS) - 1:
            tr.set_xlabel('Position along the assembled chromosomes', labelpad=3)
    handles = [Line2D([], [], marker=FMK[k], ls='', ms=3.6, mfc=c, mec='white', mew=0.25, label=l) for k, l, c in FUNC]
    handles += [Line2D([], [], marker='d', ls='', ms=3.6, mfc=MITO, mec='white', mew=0.25, label='Mitogenome bin'),
                Line2D([], [], marker='o', ls='', ms=2.4, mfc='#9aa0a8', mec='none', label='Other bin ≥ 50×'),
                Line2D([], [], marker='^', ls='', ms=3.2, mfc=sd.INK, mec='none', label='Window above 4×'),
                Line2D([], [], color=SKIN, lw=0.8, label=' Zebrafish skin tissue')]
    fig.legend(handles=handles, loc='upper center', bbox_to_anchor=(0.53, 0.998), ncol=6, handletextpad=0.0, columnspacing=1.4, fontsize=7)
    sd.save(fig, out)
    print('->', out)


if __name__ == '__main__':
    main()
