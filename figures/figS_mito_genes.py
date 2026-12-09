#!/usr/bin/env python3
"""Supplementary figure: read density of every mitochondrial gene, and coverage along the linear references.

(a) Length-corrected read density of the mitochondrial genes in the five species (fig4_mito_genes.py);
(b) coverage along the linear mitogenome reference of the two deeply sequenced samples (fig4_mito_qpcr.py).

usage: figS_mito_genes.py MITO_GENES_DIR READS_NPZ_DIR OUT.png
"""
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import fig4_mito_genes as f4
import species_data as sd
from fig4_mito_qpcr import draw_coverage


def main():
    mito_dir, npz_dir, out = sys.argv[1:4]
    share, _ = f4.density_table(mito_dir, npz_dir)
    sd.style(plt)
    fig = plt.figure(figsize=(7.0, 7.8))
    ax_a = fig.add_axes([0.165, 0.125, 0.30, 0.765])
    cax = fig.add_axes([0.165, 0.075, 0.30, 0.011])
    f4.draw(ax_a, cax, share)
    ax_b = fig.add_axes([0.625, 0.5, 0.355, 0.36])
    draw_coverage(ax_b, mito_dir, npz_dir)
    fig.text(0.012, 0.975, 'a', fontsize=10, fontweight='bold', color=sd.INK, va='top')
    fig.text(0.545, 0.9, 'b', fontsize=10, fontweight='bold', color=sd.INK, va='top')
    sd.save(fig, out)
    print('->', out)


if __name__ == '__main__':
    main()
