#!/usr/bin/env python3
"""Figure 4: the nuclear bins denser than the mitogenome, their function, and five of the loci.

(a) every nuclear 1-kb bin whose BRD exceeds the mean BRD of the mitogenome of the same sample, as one dot
    placed at its BRD relative to that mean and coloured by function (above_mito_function.tsv);
(b) share of the reads of these bins by function; right: bins, loci (runs of adjacent bins) and the reads of
    these bins relative to all reads on the mitogenome;
(c-g) BRD of consecutive 1-kb bins across five loci, relative to the mitogenome mean (dashed line) on one shared
    log axis, drawn as stepped profiles coloured by function where the bin exceeds the mitogenome mean; panel widths
    are proportional to the length of the locus.

usage: fig3_hotspots.py above_mito_function.tsv OUT.png
"""
import sys

import matplotlib
import matplotlib.ticker
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

import species_data as sd

FUNC = [('rDNA45', '45S rDNA', '#0072B2'), ('rDNA5S', '5S rDNA', '#56B4E9'), ('satellite', 'Satellite DNA', '#E69F00'),
        ('smallRNA', 'tRNA / snRNA gene', '#009E73'), ('TE', 'Transposable element', '#CC79A7'),
        ('protein', 'Protein-coding gene', '#D55E00'), ('none', 'No annotation', '#8a8a8a')]
FCOL = {k: c for k, _, c in FUNC}
FMK = {'rDNA45': 'o', 'rDNA5S': 's', 'satellite': '^', 'smallRNA': 'D', 'TE': 'v', 'protein': 'P', 'none': 'X'}   # redundant with colour
BASE = '#c9cdd2'
FLOOR = 0.03      # lower limit of the locus profiles (x mitogenome)
# sample, chromosome label, first and last bin start (bp), title
LOCI = [('CC', 'B13', 0, 84000, '45S rDNA array'), ('PP', '10', 0, 55000, '45S rDNA array'),
        ('JY', '47', 15240000, 15272000, '5S rDNA cluster'), ('JY', '36', 3268000, 3296000, '263-bp satellite'),
        ('GC', 'B25', 23474000, 23526000, '137-bp satellite')]


def swarm(x, width=0.4, step=0.05, dx=0.017):
    """y offsets for a one-row beeswarm of log10 values (points within dx stack symmetrically)."""
    order = np.argsort(x)
    y = np.zeros(len(x))
    placed = []
    for i in order:
        k = 0
        while True:
            off = ((k + 1) // 2) * step * (1 if k % 2 else -1)
            if all(abs(x[i] - px) > dx or abs(off - py) > step * 0.9 for px, py in placed[-60:]):
                break
            k += 1
        y[i] = off
        placed.append((x[i], off))
    m = np.abs(y).max()
    return y * (width / m) if m > width else y


def main():
    f = pd.read_csv(sys.argv[1], sep='\t', dtype={'chrom': str})
    sd.style(plt)
    fig = plt.figure(figsize=(7.0, 5.5))
    top = fig.add_gridspec(1, 2, width_ratios=[1.55, 1], wspace=0.05, left=0.125, right=0.885, top=0.915, bottom=0.535)
    a, b = fig.add_subplot(top[0, 0]), fig.add_subplot(top[0, 1])
    bot = fig.add_gridspec(1, 5, width_ratios=[84, 55, 32, 28, 52], wspace=0.16, left=0.085, right=0.985, top=0.385, bottom=0.095)
    n = len(sd.SPECIES)
    bins = {}
    for k, (code, name, latin, col, _) in enumerate(sd.SPECIES):
        bn = sd.load_bins(code)
        bins[code] = bn
        mt = bn[bn.type == 'mito']
        mito = mt.fold.mean()
        g = f[f['sample'] == code].merge(bn[['id', 'start', 'fold']], on=['id', 'start']).sort_values(['id', 'start'])
        y0 = n - 1 - k
        rel = g.fold.values / mito
        off = swarm(np.log10(rel)) if len(g) > 1 else np.zeros(len(g))
        for fk in FMK:
            sel = (g.func == fk).values
            a.scatter(rel[sel], (y0 + off)[sel], s=6.5, marker=FMK[fk], color=FCOL[fk], lw=0.2, edgecolor='white', zorder=3)
        a.text(-0.03, y0, name, transform=a.get_yaxis_transform(), ha='right', va='center', fontsize=7.5, color=sd.INK,
               fontweight='bold')            # colour is reserved for function
        # composition of the reads in these bins
        share = g.groupby('func').reads.sum().reindex([k_ for k_, _, _ in FUNC]).fillna(0)
        left = 0
        for fk, v in (100 * share / share.sum()).items():
            if v > 0:
                b.barh(y0, v, left=left, height=0.46, color=FCOL[fk], lw=0)
                if v >= 9:
                    b.text(left + v / 2, y0, f'{v:.0f}', ha='center', va='center', fontsize=7, color='white')
                left += v
        loci = int(((g.id != g.id.shift()) | (g.start - g.start.shift() != 1000)).sum())
        ratio = g.reads.sum() / mt.reads.sum()
        b.text(1.04, y0, f'{len(g)} bin{"s" if len(g) > 1 else ""}', transform=b.get_yaxis_transform(), fontsize=7, va='center',
               color=sd.INK)
        print(f'{code}: {len(g)} bins, {loci} loci, {ratio:.2g}x mitogenome reads')
    a.axvline(1, color=sd.INK, lw=0.5, ls=(0, (4, 2)), zorder=1)
    a.set_xscale('log'); a.set_xlim(0.85, 40); a.set_ylim(-0.55, n - 0.45)
    a.set_xticks([1, 2, 5, 10, 20]); a.set_xticklabels(['1', '2', '5', '10', '20']); a.minorticks_off()
    a.set_yticks([]); a.spines['left'].set_visible(False)
    a.set_xlabel('Read density relative to the mitogenome')
    b.set_xlim(0, 100); b.set_ylim(-0.55, n - 0.45); b.set_yticks([]); b.spines['left'].set_visible(False)
    b.set_xticks([0, 50, 100]); b.set_xlabel('Share of their reads (%)')
    handles = [Line2D([], [], marker=FMK[k], ls='', ms=3.8, mfc=c, mec='white', mew=0.25, label=l) for k, l, c in FUNC]
    fig.legend(handles=handles, loc='upper center', bbox_to_anchor=(0.5, 1.0), ncol=7, handletextpad=0.0, columnspacing=1.0,
               fontsize=7)
    fig.text(0.012, 0.925, 'a', fontsize=10, fontweight='bold', va='bottom')
    b.text(0.0, 1.02, 'b', transform=b.transAxes, fontsize=10, fontweight='bold', va='bottom')
    # locus tracks: BRD relative to the mitogenome on one shared log axis, as stepped profiles
    first = None; tracks = []
    for k, (code, chrom, s0, e, title) in enumerate(LOCI):
        ax = fig.add_subplot(bot[0, k], sharey=first) if first else fig.add_subplot(bot[0, k])
        first = first or ax
        bn = bins[code]
        mito = bn[bn.type == 'mito'].fold.mean()
        g = bn[(bn.label == chrom) & (bn.start >= s0) & (bn.start < e)].merge(
            f[f['sample'] == code][['id', 'start', 'func']], on=['id', 'start'], how='left').sort_values('start')
        x = (g.start.values - s0) / 1000
        v = np.clip(g.fold.values / mito, FLOOR, None)
        ax.bar(x, v - FLOOR, bottom=FLOOR, width=1.0, align='edge', color=[FCOL.get(q, BASE) for q in g.func], lw=0, zorder=2)
        ax.stairs(v, np.r_[x, x[-1] + 1], baseline=None, color=sd.INK, lw=0.45, zorder=3)
        ax.axhline(1, color=sd.INK, lw=0.5, ls=(0, (4, 2)), zorder=4)
        ax.set_xlim(0, (e - s0) / 1000)
        ax.set_yscale('log'); ax.set_ylim(FLOOR, 40)
        ax.set_xlabel(f'Chr {chrom} (kb)')
        if k != 3:      # e and f are both crucian carp: one name over the pair
            ax.text(0.0, 1.13, sd.NAME[code], transform=ax.transAxes, fontsize=7.5, fontweight='bold', color=sd.INK, va='bottom')
        ax.text(0.0, 1.03, title, transform=ax.transAxes, fontsize=7, color=sd.MUTED, va='bottom')
        ax.text(-0.04 if k else -0.20, 1.13, 'cdefg'[k], transform=ax.transAxes, fontsize=10, fontweight='bold', va='bottom', ha='right')
        ax.xaxis.set_major_locator(matplotlib.ticker.MultipleLocator(20))
        tracks.append(ax)
    for k, ax in enumerate(tracks):
        ax.set_yticks([0.1, 1, 10]); ax.set_yticklabels(['0.1', '1', '10']); ax.minorticks_off()
        if k == 0:
            ax.set_ylabel('Read density (× mitogenome)')
        else:
            ax.tick_params(axis='y', labelleft=False, length=0); ax.spines['left'].set_visible(False)
    sd.save(fig, sys.argv[2])
    print('->', sys.argv[2])


if __name__ == '__main__':
    main()
