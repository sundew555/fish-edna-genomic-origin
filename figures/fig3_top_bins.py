#!/usr/bin/env python3
"""Figure 3: nuclear bins denser than the mitogenome, by function, and the 30 densest bins of two species.

(a) number of nuclear 1-kb bins whose BRD exceeds the mean BRD of the mitogenome, stacked by functional class
(above the bars: bins and loci, i.e. runs of adjacent bins); (b) share of the reads in these bins by class (above
the bars: their reads relative to all mitogenome reads); (c, d) the 30 densest bins of common carp and crucian
carp as Cleveland dot plots (figS_top_bins.py draws the other three species for Figure S2). Dot plots share one
log x-axis; the dashed line marks the hotspot threshold. Bins are labelled on the left by chromosome : bin number
and the start of the bin (Mb; kb for the mitogenome) and on the right by their homology annotation
(top_bins_function.py). BRD relative to the mean nuclear bin of the sample. No grid lines (journal style).

The megablast table written here classes nuclear bins by the best BLAST
hit against NCBI core_nt that passes identity > 90% and query coverage > 90%: rRNA (title names
a ribosomal RNA gene or rDNA), other hit, or no hit; mitochondrial bins are shown separately.
Bins without a hit at these thresholds but with an rDNA hit at identity > 80% and query coverage
> 50% (divergent spacer copies) are marked as rDNA-like.
Also writes the per-bin megablast annotation table (input of top_bins_function.py).

usage: fig3_top_bins.py top30_bins.tsv blast_core_nt.tsv fig3_function.tsv above_mito_function.tsv OUT.png \
           OUT_annotation.tsv
"""
import re
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import species_data as sd
from matplotlib.lines import Line2D

HOT = 50                 # hotspot threshold, as in Figure 1
XLIM = (30, 6000)
FUNC = [('mito', 'Mitochondrial gene', '#4d4d4d'), ('rDNA45', '45S rDNA (incl. spacers)', '#0072B2'),
        ('rDNA5S', '5S rDNA', '#56B4E9'), ('satellite', 'Satellite DNA', '#E69F00'),
        ('smallRNA', 'tRNA / snRNA genes', '#009E73'), ('TE', 'Transposable element', '#CC79A7'),
        ('protein', 'Protein-coding gene', '#D55E00'), ('none', 'No annotation', '#d9d9d9')]
FCOL = {k: c for k, _, c in FUNC}
SHORT = [('LTR retrotransposon ', 'LTR/'), ('DNA transposon ', 'DNA/'), ('45S rDNA spacer-like', '45S spacer-like'),
         ('satellite DNA (', 'satellite ('), ('5S rDNA array', '5S rDNA'), ('LINE ', 'LINE/'), ('SINE ', 'SINE/'),
         ('tRNA-derived SINE', 'SINE/tRNA'), ('tRNA genes (', 'tRNA ('), ('tRNA gene (', 'tRNA ('),
         ('snRNA genes', 'snRNA'), ('snRNA gene', 'snRNA')]

RRNA = re.compile(r'ribosomal RNA|rRNA|\brDNA\b|ribosomal DNA|18S|28S|5\.8S|\b5S\b|45S|ITS[12]?\b|'
                  r'internal transcribed spacer|intergenic spacer|\bIGS\b', re.I)


def annotate(top, blast_file):
    if 'class' in top.columns:          # already annotated (the table written by an earlier run)
        return top.drop(columns=['fold'], errors='ignore')
    try:
        b = pd.read_csv(blast_file, sep='\t', header=None,
                        names=['q', 'sacc', 'pident', 'length', 'qlen', 'qcovs', 'qcovhsp', 'evalue',
                               'bitscore', 'staxids', 'sscinames', 'stitle'])
    except FileNotFoundError:
        b = pd.DataFrame(columns=['q', 'pident', 'qcovs', 'bitscore', 'stitle', 'sscinames', 'sacc'])
    b['sample'] = b.q.str.split('|').str[0]
    b['bin'] = b.q.str.split('|').str[1]
    ok = b[(b.pident > 90) & (b.qcovs > 90)]
    loose = b[(b.pident > 80) & (b.qcovs > 50) & b.stitle.str.contains(RRNA, na=False)]
    rr_loose = set(zip(loose['sample'], loose['bin']))
    best = ok.sort_values('bitscore', ascending=False).groupby(['sample', 'bin']).head(1)
    any_rrna = ok[ok.stitle.str.contains(RRNA, na=False)].groupby(['sample', 'bin']).head(1)
    top = top.merge(best[['sample', 'bin', 'sacc', 'pident', 'qcovs', 'sscinames', 'stitle']],
                    on=['sample', 'bin'], how='left')
    rr = set(zip(any_rrna['sample'], any_rrna['bin']))
    cls = []
    for t in top.itertuples():
        if t.type == 'mito':
            cls.append('mito')
        elif (t.sample, t.bin) in rr:
            cls.append('rRNA')
        elif isinstance(t.stitle, str):
            cls.append('other')
        elif (t.sample, t.bin) in rr_loose:
            cls.append('rDNA_like')
        else:
            cls.append('none')
    top['class'] = cls
    return top


def label(r):
    """chromosome : bin number, then the start of the bin (Mb; kb on the mitogenome)."""
    name = r.bin.replace('_bin', ' : ')
    if r.type == 'mito':
        return f'{name}  ({r.start / 1e3:.0f} kb)'
    return f'{name}  ({r.start / 1e6:.3f} Mb)'


def short(label):
    for a, b in SHORT:
        label = label.replace(a, b)
    return label


def dot_panel(ax, t, mean, letter, hot_label=False):
    """Cleveland dot plot of one species' top-30 bins (t sorted by rank), with left and right labels."""
    t = t.sort_values('rank').iloc[::-1]
    fold = t.reads / mean
    y = range(len(t))
    ax.axvline(HOT, color=sd.MUTED, lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.scatter(fold, y, s=12, c=[FCOL[c] for c in t['func']], edgecolors=sd.INK, linewidths=0.3, zorder=3)
    ax.set_yticks(y)
    ax.set_yticklabels([label(r) for r in t.itertuples()], fontsize=7)
    for yi, r in zip(y, t.itertuples()):
        ax.text(1.03, yi, short(r.function), transform=ax.get_yaxis_transform(), fontsize=7, va='center',
                color=sd.INK)
    ax.set_xscale('log')
    ax.set_xlim(*XLIM)
    ax.set_ylim(-0.8, len(t) - 0.2)
    ax.set_xlabel('BRD (× mean nuclear bin)')
    ax.set_title(sd.NAME[t['sample'].iloc[0]], loc='left', fontsize=8)
    ax.tick_params(axis='y', length=0)
    sd.clean_axes(ax)
    if hot_label:
        ax.text(HOT * 1.08, len(t) - 0.6, 'hotspot\nthreshold', fontsize=7, color=sd.MUTED, va='top')
    w = ax.get_position().width * ax.figure.get_figwidth()
    ax.text(-0.85 / w, 1.01, letter, transform=ax.transAxes, fontsize=10, fontweight='bold', color=sd.INK,
            va='bottom')


def loci(t):
    """Number of runs of adjacent bins."""
    t = t.sort_values(['id', 'start'])
    return int(((t.id != t.id.shift()) | (t.start != t.end.shift())).sum())


def stacked(a1, a2, f, codes):
    """(a) bins above the mitogenome by class, (b) share of their reads by class. Returns the summary table."""
    nuclear = [x for x in FUNC if x[0] != 'mito']
    keys = [k for k, _, _ in nuclear]
    nb = f.pivot_table(index='sample', columns='func', values='bin', aggfunc='count').reindex(codes).reindex(
        columns=keys).fillna(0)
    rd = f.pivot_table(index='sample', columns='func', values='reads', aggfunc='sum').reindex(codes).reindex(
        columns=keys).fillna(0)
    share = rd.div(rd.sum(axis=1), axis=0) * 100
    mito = {c: sd.load_bins(c).query('type == "mito"') for c in codes}
    x = np.arange(len(codes))
    for ax, d in ((a1, nb), (a2, share)):
        bottom = np.zeros(len(codes))
        for k, lab, col in nuclear:
            ax.bar(x, d[k], 0.66, bottom=bottom, color=col, edgecolor='white', linewidth=0.4)
            bottom += d[k].values
        ax.set_xticks(x, [(sd.NAME[c].replace(' ', '\n', 1) if c != 'PP' else 'Rosy\nbitterling')
                          + f'\n({mito[c].fold.mean():.0f}×)' for c in codes])
        ax.tick_params(axis='x', length=0, labelsize=7)
        sd.clean_axes(ax)
    vs_mito = []
    for i, c in enumerate(codes):
        t = f[f['sample'] == c]
        n, m = len(t), loci(t)
        vs_mito.append(t.reads.sum() / mito[c].reads.sum())
        a1.text(i, nb.loc[c].sum() + nb.sum(axis=1).max() * 0.015, f'{n} bin{"s" * (n != 1)}\n'
                f'{m} loc{"i" if m != 1 else "us"}', ha='center', va='bottom', fontsize=7, color=sd.INK)
        a2.text(i, 101.5, f'{vs_mito[-1]:.2g}×', ha='center', va='bottom', fontsize=7, color=sd.INK)
    a1.set_ylim(0, nb.sum(axis=1).max() * 1.18)
    a1.set_ylabel('Bins above the mitogenome')
    a2.set_ylim(0, 108)
    a2.set_yticks([0, 25, 50, 75, 100])
    a2.set_ylabel('Share of their reads (%)')
    a2.text(0.5, 1.07, 'reads relative to the whole mitogenome', transform=a2.transAxes, ha='center',
            fontsize=7, color=sd.MUTED)
    summ = pd.concat({'bins': nb.astype(int), 'read_share_pct': share.round(1)}, axis=1)
    summ['total_bins'] = nb.sum(axis=1).astype(int)
    summ['loci'] = [loci(f[f['sample'] == c]) for c in codes]
    summ['mito_fold'] = [round(mito[c].fold.mean(), 1) for c in codes]
    summ['reads_vs_mito'] = np.round(vs_mito, 2)
    return summ


def legend_handles(keys=None):
    return [Line2D([], [], ls='', marker='o', ms=5, mfc=c, mec=sd.INK, mew=0.3, label=l)
            for k, l, c in FUNC if keys is None or k in keys]


def read_top(top_file, blast_file, func_file):
    top = annotate(pd.read_csv(top_file, sep='\t'), blast_file)
    func = pd.read_csv(func_file, sep='\t')[['sample', 'bin', 'func', 'label']].rename(columns={'label': 'function'})
    return top, top.merge(func, on=['sample', 'bin'], how='left')


def main():
    top_file, blast_file, func_file, above_file, out, table = sys.argv[1:7]
    top, tf = read_top(top_file, blast_file, func_file)
    above = pd.read_csv(above_file, sep='\t')
    sd.style(plt)
    W, H = 7.0, 5.5
    fig = plt.figure(figsize=(W, H))
    r1_h, r1_y = 1.7, H - 0.3 - 1.7
    a1 = fig.add_axes([0.55 / W, r1_y / H, 2.2 / W, r1_h / H])
    a2 = fig.add_axes([3.33 / W, r1_y / H, 2.2 / W, r1_h / H])
    summ = stacked(a1, a2, above, sd.CODES)
    sd.panel_letter(a1, 'a', x=-0.24, y=1.03)
    sd.panel_letter(a2, 'b', x=-0.24, y=1.03)
    fig.legend(handles=legend_handles(), loc='upper left', bbox_to_anchor=(5.58 / W, (H - 0.3) / H), frameon=False,
               fontsize=7, title='Function of the bin', title_fontsize=7.5, alignment='left', handletextpad=0.2,
               borderaxespad=0)
    ax_w, ax_h = 1.32, 2.15
    for k, (code, x0) in enumerate((('CC', 1.04), ('JY', 4.55))):
        ax = fig.add_axes([x0 / W, 0.5 / H, ax_w / W, ax_h / H])
        mean = sd.load_bins(code).attrs['mean_nuclear']
        dot_panel(ax, tf[tf['sample'] == code], mean, 'cd'[k], hot_label=(k == 0))
    for code in sd.CODES:
        mean = sd.load_bins(code).attrs['mean_nuclear']
        top.loc[top['sample'] == code, 'fold'] = top.loc[top['sample'] == code, 'reads'] / mean
    sd.save(fig, out)
    top.to_csv(table, sep='\t', index=False, float_format='%.4g')
    summ.to_csv(out.rsplit('.', 1)[0] + '_summary.tsv', sep='\t')
    pd.set_option('display.width', 250)
    print(summ.to_string())
    print('->', out)


if __name__ == '__main__':
    main()
