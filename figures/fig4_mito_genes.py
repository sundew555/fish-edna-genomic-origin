#!/usr/bin/env python3
"""Length-corrected read density of mitochondrial genes in the five species.

Counts per gene (mito_genes.py on the mitogenome-only alignments) count every alignment that
overlaps a gene, so a gene of length L collects reads starting anywhere in a window of
L + r - 1 bp (r = mean aligned length of the sample, from READS_NPZ_DIR/CODE.mito.npz). Reads per
kb of this effective length are divided by the pooled density of all genes of the sample
(sum of reads / sum of effective lengths), so that 1 means average and samples of different
depth are comparable. Genes are grouped by type and ordered by the mean relative density; the two
tRNA-Leu and tRNA-Ser genes are named by their anticodon family in genome order.
Used by fig3_mitogenome.py (Figure 3c) and figS_mito_genes.py (Figure S3).

usage: fig4_mito_genes.py MITO_GENES_DIR READS_NPZ_DIR OUT.png OUT_table.tsv
"""
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np
import pandas as pd

import species_data as sd

NAMES = {'COX1': 'COI', 'COX2': 'COII', 'COX3': 'COIII', 'CYTB': 'Cytb', 'ATP6': 'ATP6', 'ATP8': 'ATP8',
         'D-loop': 'Control region'}
DUPLICATES = {'tRNA-Leu': ['tRNA-Leu (UUR)', 'tRNA-Leu (CUN)'], 'tRNA-Ser': ['tRNA-Ser (UCN)', 'tRNA-Ser (AGY)']}
TYPES = ['protein-coding', 'rRNA', 'control region', 'tRNA']
TYPE_LABEL = {'protein-coding': 'Protein-coding', 'rRNA': 'rRNA', 'control region': 'Control\nregion',
              'tRNA': 'tRNA'}


def mean_aligned_length(npz_dir, code):
    z = np.load(f'{npz_dir}/{code}.mito.npz')
    return float((z['mt_end'] - z['mt_start']).mean())


def load(d, code, read_len):
    g = pd.read_csv(f'{d}/{code}.tsv', sep='\t').sort_values('start')
    names = []
    seen = {}
    for n in g.gene:
        if n in DUPLICATES:
            names.append(DUPLICATES[n][seen.get(n, 0)])
            seen[n] = seen.get(n, 0) + 1
        else:
            names.append(NAMES.get(n, n))
    g['name'] = names
    g['eff_length'] = g.length + read_len - 1
    g['rpk'] = 1000 * g.reads / g.eff_length
    g['rel'] = g.rpk / (1000 * g.reads.sum() / g.eff_length.sum())
    return g.set_index('name')


def density_table(d, npz_dir):
    """Relative density per gene (rows) and species (columns), with type, mean, lengths and reads per kb."""
    read_len = {c: mean_aligned_length(npz_dir, c) for c in sd.CODES}
    print('mean aligned length:', {c: round(v, 1) for c, v in read_len.items()})
    genes = {c: load(d, c, read_len[c]) for c in sd.CODES}
    share = pd.DataFrame({c: g.rel for c, g in genes.items()})[sd.CODES]
    rpk = pd.DataFrame({f'{c}_reads_per_kb': g.rpk for c, g in genes.items()})
    length = pd.DataFrame({f'{c}_length': g.length for c, g in genes.items()})
    gtype = pd.concat([g.gene_type for g in genes.values()]).groupby(level=0).first()
    share['type'] = gtype
    share['mean'] = share[sd.CODES].mean(axis=1)
    share['type_order'] = share.type.map({t: i for i, t in enumerate(TYPES)})
    share = share.sort_values(['type_order', 'mean'], ascending=[True, False]).drop(columns='type_order')
    v = share[sd.CODES].to_numpy(float)
    v = v[~np.isnan(v)]
    print(f'relative density: range {v.min():.2f}-{v.max():.2f}, CV {v.std() / v.mean():.2f}; '
          f'{(abs(np.log2(v)) <= np.log2(1.5)).mean():.1%} of cells within 1.5-fold of 1')
    return share, share.join(length).join(rpk)


def draw(ax, cax, share, bracket_x=-0.44, fs=7):
    """Heatmap of relative density on ax, horizontal colour bar on cax."""
    m = share[sd.CODES].to_numpy(float)
    cmap = plt.get_cmap('RdBu_r').copy()
    cmap.set_bad('#f0efec')
    norm = LogNorm(vmin=1 / 3, vmax=3)                  # symmetric on the log scale around 1 (= average)
    im = ax.imshow(np.ma.masked_invalid(m), aspect='auto', cmap=cmap, norm=norm)
    for i in range(m.shape[0]):
        for j in range(m.shape[1]):
            v = m[i, j]
            txt = 'n.a.' if np.isnan(v) else f'{v:.2f}'
            ax.text(j, i, txt, ha='center', va='center', fontsize=fs,
                    color='white' if (not np.isnan(v) and abs(np.log(v)) > 0.7 * np.log(3)) else sd.INK)
    ax.set_xticks(range(len(sd.CODES)))
    ax.set_xticklabels([sd.NAME[c] for c in sd.CODES], rotation=35, ha='left', rotation_mode='anchor', fontsize=7.5)
    ax.xaxis.tick_top()
    ax.set_yticks(range(len(share)))
    ax.set_yticklabels(share.index, fontsize=7.5)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    # gene-type brackets and separators
    pos = 0
    for t in TYPES:
        n = int((share.type == t).sum())
        if not n:
            continue
        if pos:
            ax.axhline(pos - 0.5, color='white', lw=2)
        if n > 1:                                  # a single row (control region) is named by its label
            ax.annotate('', xy=(bracket_x, pos - 0.4), xytext=(bracket_x, pos + n - 0.6),
                        xycoords=('axes fraction', 'data'), arrowprops=dict(arrowstyle='-', color=sd.MUTED, lw=0.8))
            ax.text(bracket_x - 0.03, pos + (n - 1) / 2, TYPE_LABEL[t], transform=ax.get_yaxis_transform(),
                    rotation=90, ha='right', va='center', fontsize=7.5, color=sd.INK)
        pos += n
    cb = ax.figure.colorbar(im, cax=cax, orientation='horizontal')
    cb.set_label('Reads per kb of effective length,\nrelative to the sample mean', fontsize=7.5)
    cb.set_ticks([1 / 3, 0.5, 1, 2, 3])
    cb.set_ticklabels(['0.33', '0.5', '1', '2', '3'])
    cb.minorticks_off()
    cb.ax.tick_params(labelsize=7)
    cb.outline.set_linewidth(0.4)
    return im


def main():
    d, npz_dir, out, table = sys.argv[1:5]
    share, full = density_table(d, npz_dir)
    full.to_csv(table, sep='\t', float_format='%.3f')

    sd.style(plt)
    fig = plt.figure(figsize=(4.2, 7.4))
    ax = fig.add_axes([0.36, 0.11, 0.5, 0.79])
    cax = fig.add_axes([0.36, 0.06, 0.5, 0.012])
    draw(ax, cax, share)
    sd.save(fig, out)
    print(share.round(2).head(10).to_string())
    print('->', out)


if __name__ == '__main__':
    main()
