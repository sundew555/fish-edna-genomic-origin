#!/usr/bin/env python3
"""Supplementary figure: the 30 densest bins of each species as Cleveland dot plots (two per row).

usage: figS_top_bins.py top30_bins.tsv blast_core_nt.tsv fig3_function.tsv OUT.png [CODE ...]
       Figure S4 is drawn in two parts: ... OUT_a.png CC CI MP JY and ... OUT_b.png GC PP ZF
       (default: all seven libraries; the annotated table fig3_annotation.tsv can be passed as top30_bins.tsv)
"""
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import species_data as sd
from fig3_top_bins import dot_panel, legend_handles, read_top



def main():
    top_file, blast_file, func_file, out = sys.argv[1:5]
    _, tf = read_top(top_file, blast_file, func_file)
    sd.style(plt)
    codes = sys.argv[5:] or sd.CODES
    # 30 rows of 7-pt labels need about 3.35 in per panel, so at most four panels fit on one page:
    # the seven libraries are drawn as two figures (a-d, e-g) by calling the script twice
    ax_w, ax_h, gap = 0.95, 3.3, 0.7
    rows = (len(codes) + 1) // 2
    W, H = 7.0, 0.3 + rows * ax_h + (rows - 1) * gap + (0.75 if len(codes) % 2 == 0 else 0.5)
    fig = plt.figure(figsize=(W, H))
    for k, code in enumerate(codes):
        x0, y0 = (1.22, 4.62)[k % 2], H - 0.3 - ax_h - (k // 2) * (ax_h + gap)
        ax = fig.add_axes([x0 / W, y0 / H, ax_w / W, ax_h / H])
        mean = sd.load_bins(code).attrs['mean_nuclear']
        dot_panel(ax, tf[tf['sample'] == code], mean, 'abcdefgh'[sd.CODES.index(code)], hot_label=(k == 0))
    present = set(tf[tf['sample'].isin(codes)].func)
    if len(codes) % 2:
        fig.legend(handles=legend_handles(present), loc='upper left', bbox_to_anchor=(4.0 / W, (0.5 + ax_h) / H),
                   frameon=False, fontsize=8, title='Function of the bin', title_fontsize=8, alignment='left')
    else:
        fig.legend(handles=legend_handles(present), loc='lower center', bbox_to_anchor=(0.5, 0), ncol=4, frameon=False, fontsize=7)
    sd.save(fig, out)
    print('->', out)


if __name__ == '__main__':
    main()
