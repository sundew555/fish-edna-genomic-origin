#!/usr/bin/env python3
"""Figure 5: qPCR copy number against read count for the 24 common carp loci.

Input is the tidy table of the qPCR validation (sample, qpcr_copies, reads, group; three replicates per
locus after filtering). Groups are the read-count classes of the bins and the mitogenome. Each replicate is
a small point; each locus is a large symbol at the geometric mean of its replicates, with a line spanning
the replicate range. Pearson r is computed on the log10-transformed locus means (n = 24).
The down-sampling panels are Figure S6 (fig_depth.py).

usage: fig5_qpcr.py tidy_qpcr_reads.csv OUT.png
"""
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from scipy import stats

import species_data as sd

# nuclear read-count classes on a sequential ramp, the mitogenome in a separate hue and marker
GROUPS = [('a1-5', '0–50', '#e3eef8', 'o'), ('b1-5', '50–100', '#9cc4e4', 'o'), ('b6-9', '100–500', '#4f97d0', 'o'),
          ('c1-5', '500–1,000', '#2266b0', 'o'), ('d1-5', '> 1,000', '#0b3a78', 'o'),
          ('m1-5', 'Mitogenome', '#1a1a1a', 'D')]


def load(path):
    return pd.read_csv(path).dropna(subset=['qpcr_copies', 'reads'])


def draw(ax, d, legend_loc='lower right', compact=False):
    """compact: only r on the panel (slope, rho and n are then given in the caption)."""
    # the three measurements of a locus are technical replicates, so the correlation is computed on the locus means
    m = d.assign(lq=np.log10(d.qpcr_copies)).groupby('sample').agg(lq=('lq', 'mean'), reads=('reads', 'first'))
    r, p = stats.pearsonr(m.lq, np.log10(m.reads))
    rho = stats.spearmanr(m.lq, m.reads)[0]
    for g, lab, col, mk in GROUPS:
        t = d[d.group == g]
        # read count (the predictor) on the horizontal axis, qPCR copy number on the vertical axis
        ax.scatter(t.reads, t.qpcr_copies, s=7, marker=mk, color=col, alpha=0.45, linewidths=0, zorder=2)
        for _, loc in t.groupby('sample'):
            q = loc.qpcr_copies
            ax.plot([loc.reads.iloc[0]] * 2, [q.min(), q.max()], color=col, lw=0.9, alpha=0.8,
                    solid_capstyle='round', zorder=2)
            ax.scatter(loc.reads.iloc[0], np.exp(np.log(q).mean()), s=26, marker=mk, color=col,
                       edgecolors='white' if mk == 'D' else sd.INK, linewidths=0.45, zorder=3)
    fit = stats.linregress(np.log10(m.reads), m.lq)
    xs = np.array([m.reads.min() / 1.6, m.reads.max() * 1.6])
    ax.plot(xs, 10 ** (fit.intercept + fit.slope * np.log10(xs)), color=sd.MUTED, lw=0.6, ls=(0, (4, 2)), zorder=1)
    if not compact:
        ax.text(xs[1], 10 ** (fit.intercept + fit.slope * np.log10(xs[1])) * 1.5, f'slope {fit.slope:.2f}', fontsize=7, color=sd.MUTED,
                ha='right', va='bottom')
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_ylim(10 ** 1.5, 10 ** 5.75)
    ax.set_xlim(10 ** -0.4, 10 ** 4.6)
    ax.set_ylabel('qPCR copy number (copies per µL of extract)')
    ax.set_xlabel('Reads in the 1-kb bin')
    ax.text(0.04, 0.97, f'$r$ = {r:.2f}' if compact else f'Pearson $r$ = {r:.2f}\nSpearman $\\rho$ = {rho:.2f}\nn = {len(m)} loci',
            transform=ax.transAxes, va='top', fontsize=7.5, color=sd.INK, linespacing=1.35)
    handles = [Line2D([], [], ls='', marker=mk, ms=5 if mk == 'o' else 4.4, mfc=c, mec='white' if mk == 'D' else sd.INK, mew=0.45, label=l)
               for _, l, c, mk in GROUPS]
    ax.legend(handles=handles, title='Read class of bin', loc=legend_loc, frameon=False, fontsize=7,
              title_fontsize=7.5, alignment='left', handletextpad=0.2, borderaxespad=0.3, labelspacing=0.35)
    sd.clean_axes(ax)
    return r, p


def main():
    d = load(sys.argv[1])
    out = sys.argv[2]
    sd.style(plt)
    fig, ax = plt.subplots(figsize=(3.15, 3.15))      # one column (80 mm)
    r, p = draw(ax, d, compact=True)
    ax.set_xticks([1, 10, 100, 1e3, 1e4]); ax.set_xticklabels(['1', '10', '100', '1,000', '10,000'])
    ax.set_yticks([1e2, 1e3, 1e4, 1e5]); ax.set_yticklabels(['100', '1,000', '10,000', '100,000'])
    ax.yaxis.labelpad = 1
    fig.subplots_adjust(left=0.2, right=0.97, top=0.97, bottom=0.14)
    sd.save(fig, out)
    print(f'r = {r:.3f}, P = {p:.3g}, n = {len(d)} ->', out)


if __name__ == '__main__':
    main()
