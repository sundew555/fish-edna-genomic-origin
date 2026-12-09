"""Shared inputs for the species-comparison figures (Figures 1-4, S1-S5).

Bin counts are recomputed from the per-alignment tables of bam_to_reads.py (identical to
bedtools coverage -counts) and restricted to the assembled chromosomes and the mitogenome.
Cross-species values are expressed relative to the mean nuclear 1-kb bin count of each sample
(fold over mean), so that samples of different sequencing depth share one scale.
"""
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.environ.get('EDNA_DATA', os.path.expanduser('~/work/edna_revision_2612/figdata'))
# published 1-kb bin counts (repository); used whenever present so that figures match the deposited tables
COUNTS = os.path.join(HERE, '..', 'paper', 'bin_counts')

# fixed order, colour and marker per library (Okabe-Ito colour-blind-safe palette; gibel carp a darker shade of crucian carp)
SPECIES = [
    ('CC', 'Common carp', 'Cyprinus carpio', '#0072B2', 'o'),
    ('CI', 'Grass carp', 'Ctenopharyngodon idella', '#D55E00', 's'),
    ('MP', 'Black carp', 'Mylopharyngodon piceus', '#009E73', '^'),
    ('JY', 'Crucian carp', 'Carassius auratus', '#E69F00', 'D'),
    ('GC', 'Gibel carp', 'Carassius gibelio', '#B07A00', 'p'),      # the gibel carp library on the gibel carp assembly
    ('PP', 'Rosy bitterling', 'Rhodeus ocellatus', '#CC79A7', 'v'),
    ('ZF', 'Zebrafish', 'Danio rerio', '#56B4E9', 'h'),            # zebrafish tank water
]
CODES = [s[0] for s in SPECIES]
NAME = {s[0]: s[1] for s in SPECIES}
LATIN = {s[0]: s[2] for s in SPECIES}
COLOUR = {s[0]: s[3] for s in SPECIES}
MARKER = {s[0]: s[4] for s in SPECIES}
INK, MUTED, GRID = '#000000', '#4d4d4d', '#d9d9d9'


def ref_dir(code):
    return f'{DATA}/refs/{code}'


def _published(code):
    f = os.path.join(COUNTS, f'{code}.bin_counts_1kb.tsv.gz')
    if not os.path.exists(f):
        return None
    c = pd.read_csv(f, sep='\t', dtype={'chromosome': str})
    return c.rename(columns={'sequence': 'id', 'chromosome': 'label'})


def load_bins(code):
    """Bins of chromosomes + mitogenome: id, start, end, label, type, reads, fold."""
    bins = _published(code)
    if bins is None:
        d = np.load(f'{DATA}/reads_npz/{code}.npz')
        lo, hi, nb = d['lo'], d['hi'], int(d['nbins'])
        counts = np.bincount(lo, minlength=nb) + np.bincount(hi[hi > lo], minlength=nb)
        ref = ref_dir(code)
        bins = pd.read_csv(f'{ref}/bins.bed', sep='\t', header=None, names=['id', 'start', 'end'])
        info = pd.read_csv(f'{ref}/seq_info.tsv', sep='\t')
        bins = bins.merge(info[['id', 'label', 'type']], on='id', how='left')
        bins['reads'] = counts
    bins = bins[bins.type.isin(['chromosome', 'mito'])].reset_index(drop=True)
    bins['label'] = bins.label.astype(str)
    mean_nuc = bins.loc[bins.type == 'chromosome', 'reads'].mean()
    bins['fold'] = bins.reads / mean_nuc
    bins.attrs['mean_nuclear'] = mean_nuc
    return bins


def seq_info(code):
    c = _published(code)
    if c is not None:
        info = c.groupby('id', sort=False).agg(label=('label', 'first'), type=('type', 'first'), length=('end', 'max')).reset_index()
    else:
        info = pd.read_csv(f'{ref_dir(code)}/seq_info.tsv', sep='\t')
    info['label'] = info.label.astype(str)
    return info[info.type.isin(['chromosome', 'mito'])].reset_index(drop=True)


def style(plt):
    """Figure style: Arial, text at least 7 pt at the printed width (178 mm; Wiley asks for legible text), 0.5-pt lines, ticks outside, editable text in PDF."""
    plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'], 'font.size': 7.5,
                         'axes.edgecolor': INK, 'axes.labelcolor': INK, 'text.color': INK, 'xtick.color': INK, 'ytick.color': INK,
                         'axes.linewidth': 0.5, 'xtick.major.width': 0.5, 'ytick.major.width': 0.5,
                         'xtick.minor.width': 0.35, 'ytick.minor.width': 0.35, 'xtick.major.size': 2.5, 'ytick.major.size': 2.5,
                         'xtick.minor.size': 1.5, 'ytick.minor.size': 1.5, 'xtick.direction': 'out', 'ytick.direction': 'out',
                         'axes.titlesize': 8, 'axes.labelsize': 8, 'xtick.labelsize': 7, 'ytick.labelsize': 7, 'legend.fontsize': 7,
                         'axes.spines.top': False, 'axes.spines.right': False, 'lines.linewidth': 1.0, 'legend.frameon': False,
                         'mathtext.fontset': 'custom', 'mathtext.rm': 'Arial', 'mathtext.it': 'Arial:italic', 'mathtext.bf': 'Arial:bold',
                         'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none', 'savefig.dpi': 600})


def clean_axes(ax):
    """Hide the top and right spines. Figures carry no grid lines."""
    for side in ('top', 'right'):
        ax.spines[side].set_visible(False)


def panel_letter(ax, letter, x=-0.18, y=1.04):
    """Bold lower-case 8-pt panel label."""
    ax.text(x, y, letter.lower(), transform=ax.transAxes, fontsize=10, fontweight='bold', color=INK, va='bottom')


def save(fig, out):
    """600-dpi PNG plus a vector PDF with editable text next to it."""
    fig.savefig(out, dpi=600, facecolor='white')
    fig.savefig(os.path.splitext(out)[0] + '.pdf', facecolor='white')
