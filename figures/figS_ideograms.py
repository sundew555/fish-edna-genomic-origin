#!/usr/bin/env python3
"""Supplementary ideograms: BRD along the chromosomes of the species not shown in Figure 1c, d.

Same drawing as Figure 1c, d (chromosomes to scale, 100-kb block means as colour, 1-kb hotspot
bins drawn individually as bands, one shared colour scale), one panel per species.

usage: figS_ideograms.py OUT.png [CODE ...]      (default: CI MP PP)
"""
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import species_data as sd
from fig1_brd_distribution import HOT, ideogram


def main():
    out = sys.argv[1]
    codes = sys.argv[2:] or ['CI', 'MP', 'PP']
    sd.style(plt)
    P = min(2.55, 7.6 / len(codes))           # inches per species; keeps the figure within 8.2 in (210 mm) of height
    fig = plt.figure(figsize=(7.0, P * len(codes) + 0.6))
    gs = fig.add_gridspec(len(codes) + 1, 1, height_ratios=[P - 0.1] * len(codes) + [0.11], hspace=0.42,
                          left=0.08, right=0.98, top=0.96, bottom=0.6 / (P * len(codes) + 0.6))
    for k, code in enumerate(codes):
        ax = fig.add_subplot(gs[k])
        bins = sd.load_bins(code)
        im = ideogram(ax, fig, bins)
        nhot = int(((bins.fold >= HOT) & (bins.type == 'chromosome')).sum())
        latin = sd.LATIN[code].replace(' ', r'\ ')
        ax.set_title(f'{sd.NAME[code]} ($\\it{{{latin}}}$)', loc='left', fontsize=8, color=sd.INK)
        ax.text(-0.065, 1.04, 'abcdefgh'[k], transform=ax.transAxes, fontsize=10, fontweight='bold',
                color=sd.INK, va='bottom')
        print(code, 'hotspot bins:', nhot)
    cax = fig.add_subplot(gs[-1])
    cb = fig.colorbar(im, cax=cax, orientation='horizontal', extend='both')
    ticks = [0.2, 0.5, 1, 2, 5, 10, 50, 100, 500, 1000]
    cb.set_ticks(ticks, labels=[f'{t:g}' for t in ticks])
    cb.ax.axvline(HOT, color='white', lw=0.8)
    cb.ax.tick_params(labelsize=7, length=2)
    cb.outline.set_linewidth(0.4)
    cb.set_label('BRD (× mean nuclear bin)', fontsize=7.5)
    pos = cax.get_position()
    cax.set_position([pos.x0 + pos.width * 0.15, pos.y0, pos.width * 0.7, pos.height])
    sd.save(fig, out)
    print('->', out)


if __name__ == '__main__':
    main()
