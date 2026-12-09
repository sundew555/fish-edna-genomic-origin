#!/usr/bin/env python3
"""Figure 2: read density at the scale of chromosomes, its concentration in few bins, and the mitogenome.

(a) cumulative share of reads carried by the densest bins (bins ranked by read count; dashed: equal density);
    dots and numbers: share of reads in the densest 1% of bins, with the share expected from Poisson sampling
    of evenly spread reads at the same depth in brackets;
(b) share of the assembled nuclear genome against share of nuclear reads, one point per chromosome, all seven
    libraries on the 1:1 line (r: Pearson correlation of chromosome length and read count);
(c) read density of each chromosome and of the mitogenome relative to the nuclear mean (reads per Mb).

usage: fig2_scale.py OUT.png
"""
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats

from matplotlib.lines import Line2D
import species_data as sd


def main():
    sd.style(plt)
    fig = plt.figure(figsize=(7.0, 3.5))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.08, 1, 1.0], wspace=0.42, left=0.075, right=0.975, top=0.84, bottom=0.17)
    b, a, c = (fig.add_subplot(gs[0, k]) for k in range(3))     # a: chromosome shares, b: concentration curve (drawn first)
    rng = np.random.default_rng(1)
    lim = 7.4
    a.plot([0, lim], [0, lim], color=sd.MUTED, lw=0.6, ls=(0, (4, 2)), zorder=1)
    a.text(lim * 0.93, lim * 0.97, '1:1', color=sd.MUTED, fontsize=7, ha='right', va='center')
    xs = np.logspace(-3, 2, 400)
    b.plot(xs, xs, color=sd.MUTED, lw=0.6, ls=(0, (4, 2)), zorder=1)
    b.plot([1, 1], [0, 60], color=sd.GRID, lw=0.6, zorder=0)
    n = len(sd.SPECIES)
    for k, (code, name, latin, col, mk) in enumerate(sd.SPECIES):
        bins = sd.load_bins(code)
        nuc = bins[bins.type == 'chromosome']
        mt = bins[bins.type == 'mito']
        g = nuc.groupby('id', sort=False).agg(label=('label', 'first'), reads=('reads', 'sum'), length=('end', 'max'))
        r = stats.pearsonr(g.length, g.reads)[0]
        x, y = 100 * g.length / g.length.sum(), 100 * g.reads / g.reads.sum()
        a.scatter(x, y, s=11, color=col, marker=mk, edgecolor='white', linewidth=0.35, zorder=3, alpha=0.95)
        a.text(0.955, 0.33 - 0.045 * k, f'{r:.2f}', transform=a.transAxes, color=sd.INK, fontsize=7, ha='right', va='center')
        a.plot(0.985, 0.33 - 0.045 * k, mk, transform=a.transAxes, color=col, ms=3.4, mec='white', mew=0.3, clip_on=False)
        if code == 'CC':
            i = (y - x).idxmax()
            a.annotate(f'{g.label[i]}\n45S rDNA array', (x[i], y[i]), xytext=(x[i] + 0.35, y[i] + 0.75), fontsize=7, color=col,
                       va='center', arrowprops=dict(arrowstyle='-', color=col, lw=0.5, shrinkA=0, shrinkB=2.5))
        # concentration curve
        v = np.sort(bins.reads.values)[::-1]
        cum = 100 * np.cumsum(v) / v.sum()
        pos = 100 * np.arange(1, len(v) + 1) / len(v)
        keep = np.unique(np.r_[np.geomspace(1, len(v), 1500).astype(int) - 1, len(v) - 1])
        b.plot(pos[keep], cum[keep], color=col, lw=1.1, zorder=3)
        top1 = np.interp(1, pos, cum)
        pois = np.sort(np.random.default_rng(7).poisson(v.mean(), len(v)))[::-1]
        exp1 = 100 * pois[:len(v) // 100].sum() / pois.sum()      # densest 1% of bins if reads were spread evenly
        print(f'{code}: densest 1% of bins hold {top1:.1f}% of reads; Poisson expectation {exp1:.1f}%')
        b.plot(1, top1, 'o', ms=3.2, mfc='white', mec=col, mew=0.9, zorder=4)
        b.text(0.17, 0.93 - 0.058 * k, f'{top1:.0f}%', transform=b.transAxes, color=col, fontsize=7, ha='right', va='center',
               fontweight='bold')
        # density of chromosomes and mitogenome relative to the nuclear mean
        mean = g.reads.sum() / g.length.sum()
        rel = g.reads / g.length / mean
        mt_rel = mt.reads.sum() / mt.end.max() / mean
        yy = n - 1 - k
        c.plot([1, mt_rel], [yy, yy], color=col, lw=0.7, alpha=0.35, zorder=2, solid_capstyle='round')
        c.scatter(rel, yy + rng.uniform(-0.2, 0.2, len(rel)), s=5, color=col, lw=0, alpha=0.75, zorder=3)
        c.scatter(mt_rel, yy, s=34, marker=mk, color=col, edgecolor='white', linewidth=0.5, zorder=4)
        c.text(mt_rel * 1.35, yy, f'{mt_rel:.0f}×', fontsize=7.5, ha='left', va='center', color=sd.INK)
    a.text(0.955, 0.33 + 0.05, 'Pearson r', transform=a.transAxes, color=sd.MUTED, fontsize=7, ha='right', va='center')
    b.text(0.03, 0.93 + 0.075, 'Densest 1% of bins', transform=b.transAxes, color=sd.MUTED, fontsize=7, va='center')
    a.set_xlim(0, lim); a.set_ylim(0, lim)
    a.set_xticks(range(0, 8, 2)); a.set_yticks(range(0, 8, 2))
    a.set_xlabel('Share of the nuclear assembly (%)'); a.set_ylabel('Share of nuclear reads (%)')
    b.set_xscale('log'); b.set_xlim(1e-3, 100); b.set_ylim(0, 112); b.set_yticks(range(0, 101, 20)); b.spines['left'].set_bounds(0, 100)
    b.set_xticks([1e-3, 1e-2, 1e-1, 1, 10, 100]); b.set_xticklabels(['0.001', '0.01', '0.1', '1', '10', '100']); b.minorticks_off()
    b.set_xlabel('Densest bins (% of all bins)'); b.set_ylabel('Cumulative share of reads (%)')
    c.plot([1, 1], [-0.6, n - 0.72], color=sd.MUTED, lw=0.6, ls=(0, (4, 2)), zorder=1)
    c.set_xscale('log'); c.set_xlim(0.45, 9000); c.set_ylim(-0.6, n - 0.3)
    c.set_xticks([1, 10, 100, 1000]); c.set_xticklabels(['1', '10', '100', '1,000']); c.minorticks_off()
    c.set_yticks([]); c.spines['left'].set_visible(False)
    c.set_xlabel('Density (× nuclear mean)')
    c.spines['bottom'].set_bounds(0.5, 4000)
    c.text(1, n - 0.5, 'chromosomes', fontsize=7, color=sd.MUTED, va='center', ha='center')
    c.text(160, n - 0.5, 'mitogenome', fontsize=7, color=sd.MUTED, va='center', ha='center')
    handles = [Line2D([], [], marker=mk, ls='', ms=4, mfc=col, mec='white', mew=0.3, label=name)
               for _, name, _, col, mk in sd.SPECIES]
    fig.legend(handles=handles, loc='upper center', bbox_to_anchor=(0.5, 1.0), ncol=len(handles), handletextpad=0.1,
               columnspacing=1.2, frameon=False)
    for ax, t, dx in ((b, 'a', -0.2), (a, 'b', -0.2), (c, 'c', -0.08)):
        sd.panel_letter(ax, t, x=dx, y=1.02)
    sd.save(fig, sys.argv[1])
    print('->', sys.argv[1])


if __name__ == '__main__':
    main()
