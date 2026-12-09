#!/usr/bin/env python3
"""Figure S6: read-density metrics against sequencing depth for the seven libraries.

Each line is one library: the mean of five random down-samples (shaded band: +/- SD), ending in its symbol
at the full-depth sample. The grey vertical band marks 44 M clean reads, about the full depth of the common,
grass and black carp samples; grey horizontal lines mark the full-depth value.

usage: fig_depth.py depth_metrics_summary.tsv OUT.png
"""
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.ticker import FixedLocator, NullLocator

import species_data as sd

SPECIES = [(s[0], s[1], s[3], s[4]) for s in sd.SPECIES]   # fixed order, colour and marker per library
PANELS = [  # metric, panel title, transform of the mean (and SD) for plotting, y limits, reference line
    ('r_length', 'Length vs reads, r', None, (0.4, 1.02), None),
    ('mito_fold', 'Mito : nuclear density', 'full', (0.6, 1.4), 1),
    ('top30_shared', 'Top 30 bins retained', None, (0, 31), 30),
    ('hot_recall', 'Hotspots recovered', None, (-0.02, 1.04), 1),
    ('rho_mito_genes', 'Mito genes, ρ', None, (0.3, 1.03), 1),
    ('nuclear_breadth', 'Bins with ≥ 1 read', None, (-0.02, 1.04), 1),
]
TICKS = {'r_length': [0.4, 0.6, 0.8, 1.0], 'mito_fold': [0.6, 0.8, 1.0, 1.2, 1.4], 'top30_shared': [0, 10, 20, 30],
         'hot_recall': [0, 0.5, 1], 'rho_mito_genes': [0.4, 0.6, 0.8, 1.0], 'nuclear_breadth': [0, 0.5, 1]}


def main():
    d = pd.read_csv(sys.argv[1], sep='\t')
    out = sys.argv[2]
    sd.style(plt)
    fig = plt.figure(figsize=(7.0, 4.4))
    x0, w, gap, y0, h, vgap = 0.075, 0.245, 0.08, 0.105, 0.31, 0.14
    # species key in one row above the panels; positions from the rendered text widths
    rend = fig.canvas.get_renderer()
    names = []
    for code, name, col, mk in SPECIES:
        names.append(fig.text(0, 0.955, name, color=col, fontsize=7, fontweight='bold', va='center'))
    widths = [t.get_window_extent(rend).width / fig.bbox.width for t in names]
    xk = 0.5 - (sum(widths) + len(widths) * 0.036) / 2
    for (code, name, col, mk), t, wd in zip(SPECIES, names, widths):
        fig.lines.append(plt.Line2D([xk + 0.005], [0.957], marker=mk, ls='', color=col, ms=3.6, mec='white', mew=0.4,
                                    transform=fig.transFigure))
        t.set_position((xk + 0.015, 0.955))
        xk += 0.015 + wd + 0.021
    for k, (m, title, tr, ylim, ref) in enumerate(PANELS):
        row, col_ = divmod(k, 3)
        ax = fig.add_axes([x0 + col_ * (w + gap), y0 + (1 - row) * (h + vgap), w, h])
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
        if row == 1:
            ax.set_xlabel('Clean reads (millions)', labelpad=1.5)
        ax.set_ylim(*ylim); ax.set_yticks(TICKS[m]); ax.tick_params(axis='y', pad=1.5)
        ax.text(-0.2, 1.07, 'abcdef'[k], transform=ax.transAxes, fontsize=10, fontweight='bold', va='bottom')
        ax.text(-0.06, 1.07, title, transform=ax.transAxes, fontsize=7.5, fontweight='bold', va='bottom')
        sd.clean_axes(ax)
    sd.save(fig, out)
    print('->', out)


if __name__ == '__main__':
    main()
