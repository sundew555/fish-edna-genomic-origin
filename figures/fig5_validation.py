#!/usr/bin/env python3
"""Figure 5: validation of the read landscape by qPCR and by down-sampling.

(a) qPCR copy number against read count for the 24 common carp loci (fig5_qpcr.py).
(b-g) Read-density metrics against sequencing depth for the seven libraries (panels of fig_depth.py): mean of five
      random down-samples (band: +/- SD), ending in the symbol of the species at the full-depth sample.

usage: fig5_validation.py tidy_qpcr_reads.csv depth_metrics_summary.tsv OUT.png
"""
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.ticker import FixedLocator, NullLocator

import fig5_qpcr as f5
import species_data as sd
from fig_depth import PANELS, SPECIES, TICKS

SHORT = {'r_length': 'Length vs reads, r', 'mito_fold': 'Mito : nuclear density', 'top30_shared': 'Top 30 bins retained',
         'hot_recall': 'Hotspots recovered', 'rho_mito_genes': 'Mito genes, ρ', 'nuclear_breadth': 'Bins with ≥ 1 read'}


def main():
    qpcr, depth, out = sys.argv[1:4]
    d = pd.read_csv(depth, sep='\t')
    sd.style(plt)
    fig = plt.figure(figsize=(7.0, 4.7))
    # a: qPCR
    ax = fig.add_axes([0.10, 0.095, 0.235, 0.735])
    r, p = f5.draw(ax, f5.load(qpcr), legend_loc='lower right', compact=True)
    ax.set_xticks([1, 10, 100, 1e3, 1e4]); ax.set_xticklabels(['1', '10', '100', '1,000', '10,000'])
    ax.set_yticks([1e2, 1e3, 1e4, 1e5]); ax.set_yticklabels(['100', '1,000', '10,000', '100,000'])
    ax.yaxis.labelpad = 1
    fig.text(0.008, 0.955, 'a', fontsize=10, fontweight='bold', va='center')
    fig.text(0.03, 0.955, 'qPCR, common carp', fontsize=8, fontweight='bold', va='center')
    # b-g: down-sampling
    x0, w, gap, y0, h, vgap = 0.415, 0.135, 0.077, 0.095, 0.31, 0.125
    # species key in two rows above panels b-g; positions from the rendered text widths
    xk, yk = x0 - 0.02, 0.965
    rend = fig.canvas.get_renderer()
    for code, name, col, mk in SPECIES:
        t = fig.text(xk + 0.014, yk, name, color=col, fontsize=7, fontweight='bold', va='center')
        wd = t.get_window_extent(rend).width / fig.bbox.width
        if xk + 0.014 + wd > 0.995:                     # wrap to the second row
            xk, yk = x0 - 0.02, yk - 0.04
            t.set_position((xk + 0.014, yk))
        fig.lines.append(plt.Line2D([xk + 0.004], [yk + 0.002], marker=mk, ls='', color=col, ms=3.6, mec='white', mew=0.4,
                                    transform=fig.transFigure))
        xk += 0.014 + wd + 0.022
    axes = []
    for k, (m, _, _, tr, ylim, ref) in enumerate(PANELS):
        row, col_ = divmod(k, 3)
        ax = fig.add_axes([x0 + col_ * (w + gap), y0 + (1 - row) * (h + vgap), w, h]); axes.append(ax)
        ax.axvspan(40e6, 48e6, color='#eef0f3', lw=0, zorder=0)
        if ref is not None:
            ax.axhline(ref, color=sd.GRID, lw=0.5, zorder=1)
        for code, name, col, mk in SPECIES:
            s = d[d['sample'] == code].sort_values('clean_reads')
            x = s.clean_reads.to_numpy()
            y, e = s[f'{m}_mean'].to_numpy(float), s[f'{m}_std'].fillna(0).to_numpy(float)
            if tr == 'full':
                y, e = y / y[-1], e / y[-1]
            ax.fill_between(x, y - e, y + e, color=col, alpha=0.16, lw=0, zorder=2)
            ax.plot(x, y, color=col, lw=1.1, solid_capstyle='round', zorder=3)
            ax.plot(x[-1], y[-1], mk, ms=4.0, mfc=col, mec='white', mew=0.5, zorder=4, clip_on=False)
        ax.set_xscale('log'); ax.set_xlim(8e5, 1.2e9)
        ax.xaxis.set_major_locator(FixedLocator([1e6, 1e7, 1e8, 1e9])); ax.xaxis.set_minor_locator(NullLocator())
        ax.set_xticklabels(['1', '10', '100', '1,000'])
        if row == 1: ax.set_xlabel('Clean reads (millions)', labelpad=1.5)
        ax.set_ylim(*ylim); ax.set_yticks(TICKS[m]); ax.tick_params(axis='y', pad=1.5)
        ax.text(-0.3, 1.07, 'bcdefg'[k], transform=ax.transAxes, fontsize=10, fontweight='bold', va='bottom')
        ax.text(-0.10, 1.07, SHORT[m], transform=ax.transAxes, fontsize=7.5, fontweight='bold', va='bottom')
        sd.clean_axes(ax)
    sd.save(fig, out)
    print(f'qPCR r = {r:.3f} ->', out)


if __name__ == '__main__':
    main()
