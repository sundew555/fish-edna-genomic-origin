#!/usr/bin/env python3
"""Figure 1: distribution of bin-level read density (BRD) in the five species.

BRD of every 1-kb bin (assembled chromosomes + mitogenome) relative to the mean nuclear bin of
the sample. (a) Proportion of bins at or above a given relative density (long tail); (b) share of
all reads carried by the densest bins; (c, d) the same densities along the chromosomes of common
carp and crucian carp (the least and one of the most deeply sequenced samples), drawn to scale as
100-kb blocks with the 1-kb hotspot bins drawn individually on top. Also writes the summary used in the Results.

usage: fig1_brd_distribution.py OUT.png OUT_summary.tsv
"""
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LogNorm
from matplotlib.patches import FancyBboxPatch, Rectangle

import species_data as sd

BLOCK = 100                       # 1-kb bins per colour block on the ideograms (100 kb)
HOT = 50                          # hotspot threshold, fold over the mean nuclear bin
IDEO = ('CC', 'JY')               # species drawn as ideograms (c, d)
NORM = LogNorm(0.2, 1000)
CMAP = plt.get_cmap('inferno').with_extremes(under=plt.get_cmap('inferno')(0.0),
                                            bad=plt.get_cmap('inferno')(0.0))   # empty blocks (log 0)
BAR = 0.64                        # ideogram width, in chromosome slots


def ideogram(ax, fig, bins):
    """Chromosomes drawn to scale: block-mean relative BRD as colour, hotspot 1-kb bins as bands."""
    nuc = bins[bins.type == 'chromosome']
    labels = list(dict.fromkeys(nuc.label))
    top = max(len(g) for _, g in nuc.groupby('label')) / 1000          # longest chromosome, Mb
    ax.set_xlim(-0.8, len(labels) + 1.2)
    ax.set_ylim(top * 1.02, -top * 0.02)
    pos = ax.get_position()
    w_in, h_in = pos.width * fig.get_figwidth(), pos.height * fig.get_figheight()
    aspect = (top * 1.04 / h_in) / ((len(labels) + 2) / w_in)           # Mb per chromosome slot, on paper
    for k, lab in enumerate(labels):
        f = nuc.fold[nuc.label == lab].to_numpy()
        nb = -(-len(f) // BLOCK)
        pad = np.full(nb * BLOCK, np.nan)
        pad[:len(f)] = f
        blocks = np.nanmean(pad.reshape(nb, BLOCK), axis=1)
        if nb > 1 and len(f) % BLOCK and len(f) % BLOCK < BLOCK // 2:  # short end block joins its neighbour
            blocks[-2:] = f[(nb - 2) * BLOCK:].mean()
        length = len(f) / 1000
        shape = FancyBboxPatch((k - BAR / 2, 0), BAR, length, mutation_aspect=aspect,
                               boxstyle=f'round,pad=0,rounding_size={BAR / 2}', fc='none',
                               ec=sd.MUTED, lw=0.35, zorder=3)
        ax.add_patch(shape)
        im = ax.imshow(blocks[:, None], extent=(k - BAR / 2, k + BAR / 2, nb * BLOCK / 1000, 0),
                       cmap=CMAP, norm=NORM, aspect='auto', interpolation='nearest', zorder=2)
        im.set_clip_path(shape)
        hot = np.flatnonzero(f >= HOT)
        hot = hot[np.argsort(f[hot])]                                    # densest drawn last
        for y, v in zip(hot / 1000, f[hot]):
            band, = ax.plot([k - BAR / 2, k + BAR / 2], [y, y], color=CMAP(NORM(v)), lw=0.8,
                            solid_capstyle='butt', zorder=2.5)
            band.set_clip_path(shape)
    # mitogenome, not to scale
    k = len(labels) + 0.4
    mt = bins.fold[bins.type == 'mito'].mean()
    ax.add_patch(Rectangle((k - BAR / 2, 0), BAR, top * 0.04, fc=CMAP(NORM(mt)), ec=sd.MUTED, lw=0.35))
    ax.text(k, top * 0.06, f'MT\n{mt:.0f}×', ha='center', va='top', fontsize=7,
            color=sd.MUTED)
    ax.set_xticks(range(len(labels)), labels, fontsize=7, rotation=90 if len(labels[-1]) > 2 or len(labels) > 40 else 0)
    ax.tick_params(axis='x', length=0, pad=2)
    ax.set_ylabel('Position (Mb)')
    for side in ('top', 'right', 'bottom'):
        ax.spines[side].set_visible(False)
    return im


def main():
    out, summary = sys.argv[1:3]
    sd.style(plt)
    fig = plt.figure(figsize=(7.0, 8.3))
    gs = fig.add_gridspec(4, 2, height_ratios=[3.0, 2.45, 2.45, 0.11], hspace=0.5, wspace=0.28,
                          left=0.08, right=0.98, top=0.905, bottom=0.055)
    a, b = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
    ideo = {code: fig.add_subplot(gs[1 + k, :]) for k, code in enumerate(IDEO)}
    cax = fig.add_subplot(gs[3, :])
    rows = []
    for code in sd.CODES:
        bins = sd.load_bins(code)
        f = bins.fold.to_numpy()
        nz = f[f > 0]
        zero = 100 * (f == 0).mean()
        x = np.sort(nz)
        ccdf = 1 - np.arange(len(x)) / len(f) - (f == 0).mean()          # P(fold >= x)
        keep = np.r_[np.flatnonzero(np.diff(x)), len(x) - 1]             # one point per distinct value
        a.plot(x[keep], 100 * ccdf[keep], color=sd.COLOUR[code], lw=1.3,
               label=f'{sd.NAME[code]} ({zero:.0f}% of bins empty)')
        if code in ideo:
            ax = ideo[code]
            im = ideogram(ax, fig, bins)
            nhot = int(((f >= HOT) & (bins.type == 'chromosome').to_numpy()).sum())
            latin = sd.LATIN[code].replace(' ', r'\ ')
            ax.set_title(f'{sd.NAME[code]} ($\\it{{{latin}}}$): {bins.attrs["mean_nuclear"]:.3g} reads per '
                         f'nuclear 1-kb bin, {nhot} hotspot bins', loc='left', fontsize=8, color=sd.INK)
        r = np.sort(bins.reads.to_numpy())[::-1]
        frac_bins = np.arange(1, len(r) + 1) / len(r)
        cum = np.cumsum(r) / r.sum()
        step = np.unique(np.geomspace(1, len(r), 400).astype(int)) - 1
        b.plot(100 * frac_bins[step], 100 * cum[step], color=sd.COLOUR[code], lw=1.3, label=sd.NAME[code])
        share = lambda q: 100 * cum[max(int(q * len(r)) - 1, 0)]
        rows.append({'sample': code, 'bins': len(f), 'mean_nuclear_reads': bins.attrs['mean_nuclear'],
                     'pct_zero': zero, 'median_fold_nuclear': np.median(f[bins.type == 'chromosome']),
                     **{f'pct_ge_{k}x': 100 * (f >= k).mean() for k in (2, 10, 50, 100)},
                     'reads_in_top_0.1pct': share(0.001), 'reads_in_top_1pct': share(0.01),
                     'reads_in_top_10pct': share(0.1),
                     'max_fold': f.max(), 'max_reads': int(bins.reads.max())})
    a.set_xscale('log')
    a.set_yscale('log')
    a.set_xlim(1e-1, 3e4)
    a.set_ylim(5e-5, 150)
    a.axvline(1, color=sd.MUTED, lw=0.6, ls=(0, (3, 2)))
    a.axvline(50, color=sd.MUTED, lw=0.6, ls=(0, (1, 2)))
    a.text(50 * 1.15, 30, 'hotspot\nthreshold', fontsize=7, color=sd.MUTED, va='top')
    a.set_xlabel('BRD relative to the mean nuclear bin')
    a.set_ylabel('Bins with at least this BRD (%)')
    b.set_xscale('log')
    b.set_xlim(1e-4, 100)
    b.set_ylim(0, 100)
    u = np.geomspace(1e-4, 100, 200)
    b.plot(u, u, color=sd.MUTED, lw=0.6, ls=(0, (3, 2)))                    # every bin equal
    b.text(0.04, 0.93, 'dashed line: equal density', transform=b.transAxes, fontsize=7, color=sd.MUTED, va='top')
    b.set_xlabel('Densest bins (% of all bins, log scale)')
    b.set_ylabel('Reads carried (% of all reads)')
    for ax in (a, b):
        sd.clean_axes(ax)
    sd.panel_letter(a, 'a', x=-0.16)
    sd.panel_letter(b, 'b', x=-0.16)
    for letter, code in zip('cd', IDEO):
        ideo[code].text(-0.065, 1.04, letter, transform=ideo[code].transAxes, fontsize=10,
                        fontweight='bold', color=sd.INK, va='bottom')
    cb = fig.colorbar(im, cax=cax, orientation='horizontal', extend='both')
    ticks = [0.2, 0.5, 1, 2, 5, 10, 50, 100, 500, 1000]
    cb.set_ticks(ticks, labels=[f'{t:g}' for t in ticks])
    cb.ax.axvline(HOT, color='white', lw=0.8)
    cb.ax.tick_params(labelsize=7, length=2)
    cb.outline.set_linewidth(0.4)
    cb.set_label(f'BRD relative to the mean nuclear bin (100-kb block mean; 1-kb bins ≥ {HOT}× drawn '
                 'individually)', fontsize=7.5)
    pos = cax.get_position()
    cax.set_position([pos.x0 + pos.width * 0.15, pos.y0, pos.width * 0.7, pos.height])
    h, l = a.get_legend_handles_labels()
    fig.legend(h, l, loc='upper center', ncol=3, frameon=False, fontsize=7.5, bbox_to_anchor=(0.5, 1.0),
               handlelength=1.8, columnspacing=1.4)
    sd.save(fig, out)
    pd.DataFrame(rows).to_csv(summary, sep='\t', index=False, float_format='%.4g')
    print(pd.DataFrame(rows).round(3).to_string(index=False))
    print('->', out)


if __name__ == '__main__':
    main()
