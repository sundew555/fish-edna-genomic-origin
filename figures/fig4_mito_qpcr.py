#!/usr/bin/env python3
"""Figure 4: mitochondrial gene density, qPCR validation and coverage along the mitogenome.

(a) Length-corrected read density of the mitochondrial genes in the five species (fig4_mito_genes.py).
(b) qPCR copy number against read count for the 24 common carp loci (fig5_qpcr.py).
(c) Read coverage along the linear mitogenome reference of the two deeply sequenced samples, from the
    mitogenome-only alignments (READS_NPZ_DIR/CODE.mito.npz), as a 101-bp running mean relative to the
    median coverage away from the reference ends. Alignments cannot span the junction where the circular
    molecule was cut, so coverage falls within one read length of either end; the first and last feature
    of each reference are labelled (CR, control region). Narrow dips inside the crucian carp mitogenome
    (labelled) are stretches where its reads carry 10-12 mismatches against the reference instead of 3-5,
    i.e. where the sequenced fish diverges from the reference record.

usage: fig4_mito_qpcr.py MITO_GENES_DIR READS_NPZ_DIR tidy_qpcr_reads.csv OUT.png OUT_table.tsv [WIDTH_IN]
  WIDTH_IN: figure width in inches (default 7.2; 7.0 for the ES&T version, the ACS double-column maximum)
"""
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import fig4_mito_genes as f4
import fig5_qpcr as f5
import species_data as sd

DEEP = ['JY', 'PP']
WINDOW = 101
EDGE = 1000                                  # coverage reference excludes this many bp at either end
LABEL = {'D-loop': 'CR', 'COX1': 'COI', 'COX2': 'COII', 'COX3': 'COIII', 'CYTB': 'Cytb'}


def coverage(npz_dir, code, length):
    z = np.load(f'{npz_dir}/{code}.mito.npz')
    diff = np.zeros(length + 1)
    np.add.at(diff, z['mt_start'], 1)
    np.add.at(diff, np.minimum(z['mt_end'], length), -1)
    cov = np.cumsum(diff)[:length]
    rel = cov / np.median(cov[EDGE:-EDGE])
    smooth = np.convolve(rel, np.ones(WINDOW) / WINDOW, mode='same')
    half = WINDOW // 2                         # the running mean is undefined within half a window of the ends
    smooth[:half] = np.nan
    smooth[-half:] = np.nan
    return rel, smooth


def end_feature(genes, length):
    """Names of the first and the last feature of the linear reference."""
    g = genes.sort_values('start')
    return LABEL.get(g.gene.iloc[0], g.gene.iloc[0]), LABEL.get(g.gene.iloc[-1], g.gene.iloc[-1])


def internal_dips(smooth, genes, below=0.5):
    """(position, minimum, gene names) of stretches below `below` away from the reference ends."""
    x = np.flatnonzero(np.nan_to_num(smooth, nan=1) < below)
    x = x[(x > EDGE) & (x < len(smooth) - EDGE)]
    out = []
    for run in np.split(x, np.flatnonzero(np.diff(x) > 1) + 1) if len(x) else []:
        i = run[np.argmin(smooth[run])]
        hit = genes[(genes.start <= i + 1) & (genes.end >= i + 1)].sort_values('start').gene
        out.append((i, smooth[i], '/'.join(LABEL.get(n, n) for n in hit)))
    return out


def draw_coverage(ax, mito_dir, npz_dir):
    lengths = {}
    for k, c in enumerate(DEEP):
        genes = pd.read_csv(f'{mito_dir}/{c}.tsv', sep='\t')
        length = int(pd.read_csv(f'{sd.ref_dir(c)}/seq_info.tsv', sep='\t').query("type == 'mito'").length.iloc[0])
        lengths[c] = length
        rel, smooth = coverage(npz_dir, c, length)
        x = np.arange(length) / 1000
        col = sd.COLOUR[c]
        ax.plot(x, smooth, color=col, lw=0.8, label=f'{sd.NAME[c]} ({length:,} bp)')
        for sl in (slice(0, 200), slice(length - 200, length)):     # unsmoothed at the reference ends
            ax.plot(x[sl], rel[sl], color=col, lw=0.8)
        first, last = end_feature(genes, length)
        y = 1.53 - 0.11 * k
        ax.text(0.1, y, first, color=col, fontsize=7, ha='left', va='center')
        ax.text(length / 1000 - 0.1, y, last, color=col, fontsize=7, ha='right', va='center')
        for n, (i, v, name) in enumerate(internal_dips(smooth, genes)):
            left = n == 0
            ax.text(i / 1000 + (-0.25 if left else 0.25), max(v, 0.04) + 0.02, name, color=col, fontsize=7,
                    ha='right' if left else 'left', va='bottom')
        print(f'{c}: ends {first} | {last}; internal dips {[(i, round(float(v), 2), g) for i, v, g in internal_dips(smooth, genes)]}')
    ax.axhline(1, color=sd.MUTED, lw=0.6, ls='--', zorder=0)
    ax.set_xlim(-0.2, max(lengths.values()) / 1000 + 0.2)
    ax.set_ylim(0, 1.6)
    ax.set_xlabel('Position on the mitogenome reference (kb)')
    ax.set_ylabel('Relative coverage')
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, 1.02), frameon=False, fontsize=7, handlelength=1.4)
    sd.clean_axes(ax)


def main():
    mito_dir, npz_dir, qpcr, out, table = sys.argv[1:6]
    share, full = f4.density_table(mito_dir, npz_dir)
    full.to_csv(table, sep='\t', float_format='%.3f')

    sd.style(plt)
    width = float(sys.argv[6]) if len(sys.argv) > 6 else 7.2
    fig = plt.figure(figsize=(width, 7.6))
    ax_a = fig.add_axes([0.165, 0.105, 0.30, 0.785])
    cax = fig.add_axes([0.165, 0.058, 0.30, 0.011])
    f4.draw(ax_a, cax, share)
    ax_b = fig.add_axes([0.625, 0.545, 0.355, 0.38])
    r, p = f5.draw(ax_b, f5.load(qpcr))
    ax_c = fig.add_axes([0.625, 0.105, 0.355, 0.32])
    draw_coverage(ax_c, mito_dir, npz_dir)
    fig.text(0.012, 0.975, 'a', fontsize=10, fontweight='bold', color=sd.INK, va='top')
    fig.text(0.545, 0.975, 'b', fontsize=10, fontweight='bold', color=sd.INK, va='top')
    fig.text(0.545, 0.46, 'c', fontsize=10, fontweight='bold', color=sd.INK, va='top')
    sd.save(fig, out)
    print(f'qPCR r = {r:.3f}, P = {p:.3g} ->', out)


if __name__ == '__main__':
    main()
