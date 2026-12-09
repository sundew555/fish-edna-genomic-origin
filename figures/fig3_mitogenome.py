#!/usr/bin/env python3
"""Figure 3: the mitogenome in the eDNA of the seven libraries.

(a) Circular map. Outer ring: genes of the crucian carp mitogenome (the gene order is the same in all
    species); inner rings: read coverage of each species from the mitogenome-only alignments, as a running
    mean relative to the median coverage, at the relative position counted from the start of tRNA-Phe.
    Alignments cannot span the point where the circular molecule was cut to make the linear reference, so
    the 150 bp on either side of that point are left blank.
(b) Share of the mitochondrial gene reads against gene length (mean and range over the seven libraries).
(c) Length-corrected read density of every gene relative to the sample mean (fig4_mito_genes.py), by species.

usage: fig3_mitogenome.py MITO_GENES_DIR READS_NPZ_DIR OUT.png
"""
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LogNorm

import fig4_mito_genes as f4
from scipy import stats
import species_data as sd

WINDOW = {'CC': 301, 'CI': 301, 'MP': 501, 'JY': 101, 'GC': 301, 'PP': 101, 'ZF': 101}   # running-mean window (bp); wider for the shallow samples
BLANK = 150
NTH = 1440
LABEL = {'D-loop': 'Control\nregion', 'COX1': 'COI', 'COX2': 'COII', 'COX3': 'COIII', 'CYTB': 'Cytb', '12S rRNA': '12S', '16S rRNA': '16S'}
TYPE_COL = {'protein-coding': '#39424e', 'rRNA': '#8792a2', 'tRNA': '#c5cad1', 'control region': '#ffffff'}
ANCHOR = 'tRNA-Phe'


def ring_values(npz_dir, mito_dir, code):
    genes = pd.read_csv(f'{mito_dir}/{code}.tsv', sep='\t')
    z = np.load(f'{npz_dir}/{code}.mito.npz')
    length = int(max(genes.end.max(), z['mt_end'].max()))
    diff = np.zeros(length + 1)
    np.add.at(diff, z['mt_start'], 1)
    np.add.at(diff, np.minimum(z['mt_end'], length), -1)
    cov = np.cumsum(diff)[:length]
    w = WINDOW[code]
    rel = np.convolve(cov / np.median(cov[1000:-1000]), np.ones(w) / w, mode='same')
    rel[:BLANK] = np.nan
    rel[-BLANK:] = np.nan
    off = int(genes.loc[genes.gene == ANCHOR, 'start'].iloc[0]) - 1
    rel = np.roll(rel, -off)                                   # position 0 = start of tRNA-Phe
    edges = np.linspace(0, length, NTH + 1).astype(int)
    with np.errstate(invalid='ignore'):
        v = np.array([np.nanmean(rel[a:b]) if np.isfinite(rel[a:b]).any() else np.nan for a, b in zip(edges[:-1], edges[1:])])
    return v, genes, length, off


def main():
    mito_dir, npz_dir, out = sys.argv[1:4]
    sd.style(plt)
    fig = plt.figure(figsize=(7.0, 4.15))
    ax = fig.add_axes([0.005, 0.02, 0.585, 0.96], projection='polar')
    ax.set_theta_zero_location('N'); ax.set_theta_direction(-1)
    ax.set_ylim(0, 1.34); ax.axis('off')
    th = np.linspace(0, 2 * np.pi, NTH + 1)
    norm = LogNorm(vmin=1 / 3, vmax=3)
    cmap = plt.get_cmap('RdBu_r').copy(); cmap.set_bad('white')
    r_out, width, gap = 0.93, 0.060, 0.010
    for k, (code, name, latin, col, _) in enumerate(sd.SPECIES):
        v, genes, length, off = ring_values(npz_dir, mito_dir, code)
        r1 = r_out - k * (width + gap)
        mesh = ax.pcolormesh(th, [r1 - width, r1], np.ma.masked_invalid(v)[None, :], cmap=cmap, norm=norm, rasterized=True, shading='flat')
        fig.text(0.2975, 0.5875 - 0.0265 * k, name, color=col, fontsize=7, fontweight='bold', ha='center', va='center')
        if code == 'JY':
            ref = (genes.assign(s=(genes.start - 1 - off) % length, e=(genes.end - off) % length), length)
    # gene ring (crucian carp)
    genes, length = ref
    g0, g1 = 0.965, 1.035
    for _, g in genes.iterrows():
        s, e = g.s, g.e if g.e > g.s else g.e + length
        a0, a1 = 2 * np.pi * s / length, 2 * np.pi * e / length
        pad = 0.004 if (a1 - a0) > 0.02 else 0.0
        ax.bar((a0 + a1) / 2, g1 - g0, width=a1 - a0 - pad, bottom=g0, color=TYPE_COL[g.gene_type],
               edgecolor='#39424e' if g.gene_type == 'control region' else 'none', lw=0.4, zorder=3)
        if g.gene_type != 'tRNA':
            mid = (a0 + a1) / 2
            deg = np.degrees(mid) % 360
            lab = LABEL.get(g.gene, g.gene)
            ax.text(mid, 1.075, lab, fontsize=7, color=sd.INK, rotation_mode='anchor', linespacing=0.9,
                    ha='left' if 8 < deg < 172 else 'right' if 188 < deg < 352 else 'center',
                    va='bottom' if (deg < 60 or deg > 300) else 'top' if 120 < deg < 240 else 'center')
    # kb ticks inside the innermost ring
    r_in = r_out - len(sd.SPECIES) * (width + gap) + gap
    for kb in range(0, 16, 4):
        a = 2 * np.pi * kb * 1000 / length
        ax.plot([a, a], [r_in - 0.012, r_in - 0.035], color=sd.MUTED, lw=0.4)
        ax.text(a, r_in - 0.075, f'{kb} kb' if kb == 0 else f'{kb}', fontsize=7, color=sd.MUTED, ha='center', va='center')
    cax = fig.add_axes([0.03, 0.12, 0.13, 0.016])
    cb = fig.colorbar(mesh, cax=cax, orientation='horizontal')
    cb.set_ticks([1 / 3, 1, 3]); cb.set_ticklabels(['0.33', '1', '3']); cb.ax.minorticks_off()
    cb.outline.set_linewidth(0.4); cb.ax.tick_params(length=2, width=0.4, labelsize=7)
    cb.set_label('Coverage relative\nto the median', fontsize=7, labelpad=2)
    hx, hy = 0.455, 0.13
    for i, (t, lab) in enumerate((('protein-coding', 'Protein-coding gene'), ('rRNA', 'rRNA gene'), ('tRNA', 'tRNA gene'))):
        fig.patches.append(matplotlib.patches.Rectangle((hx, hy - 0.035 * i), 0.016, 0.018, transform=fig.transFigure, fc=TYPE_COL[t], ec='none'))
        fig.text(hx + 0.022, hy - 0.035 * i + 0.009, lab, fontsize=7, va='center')
    # b: read share against gene length; c: length-corrected density of every gene
    MARK = ['COI', 'Cytb', '12S rRNA', '16S rRNA']
    read_len = {c: f4.mean_aligned_length(npz_dir, c) for c in sd.CODES}
    g = {c: f4.load(mito_dir, c, read_len[c]) for c in sd.CODES}
    share = pd.DataFrame({c: 100 * g[c].reads / g[c].reads.sum() for c in sd.CODES})
    length = pd.DataFrame({c: g[c].length for c in sd.CODES}).mean(axis=1)
    gtype = pd.concat([x.gene_type for x in g.values()]).groupby(level=0).first()
    rel = pd.DataFrame({c: g[c].rel for c in sd.CODES})
    m = share.mean(axis=1)
    r = stats.pearsonr(length, m)[0]
    FILL = {'protein-coding': '#39424e', 'rRNA': '#8792a2', 'tRNA': '#c5cad1', 'control region': '#ffffff'}
    bx = fig.add_axes([0.70, 0.60, 0.285, 0.315])
    # expected share if reads are spread evenly: proportional to the effective length (gene length + read length - 1)
    xx = np.geomspace(50, 3000, 200); rl = np.mean(list(read_len.values())) - 1
    bx.plot(xx, 100 * (xx + rl) / (length + rl).sum(), color=sd.MUTED, lw=0.5, ls=(0, (4, 2)), zorder=1)
    for n in m.index:
        bx.plot([length[n]] * 2, [share.loc[n].min(), share.loc[n].max()], color=sd.MUTED, lw=0.6, zorder=2)
        bx.plot(length[n], m[n], 'o', ms=3.4 if n not in MARK else 4.2, mfc=FILL[gtype[n]], mec=sd.INK, mew=0.4 if n not in MARK else 0.9, zorder=3)
    for n, (dx, dy, ha) in {'COI': (-7, 5, 'right'), '16S rRNA': (5, -8, 'left'), '12S rRNA': (-6, 4, 'right'), 'Cytb': (6, -7, 'left')}.items():
        bx.annotate(n.replace(' rRNA', ''), (length[n], m[n]), xytext=(dx, dy), textcoords='offset points', fontsize=7, color=sd.INK, ha=ha, va='center')
    bx.set_xscale('log'); bx.set_yscale('log'); bx.set_xlim(55, 3000); bx.set_ylim(0.6, 16)
    bx.set_xticks([100, 300, 1000]); bx.set_xticklabels(['100', '300', '1,000']); bx.set_yticks([1, 3, 10]); bx.set_yticklabels(['1', '3', '10']); bx.minorticks_off()
    bx.set_xlabel('Gene length (bp)', labelpad=1.5); bx.set_ylabel('Share of gene reads (%)')
    bx.text(0.04, 0.96, f'$r$ = {r:.2f}', transform=bx.transAxes, fontsize=7, va='top', linespacing=1.3)
    sd.clean_axes(bx)
    cx = fig.add_axes([0.70, 0.215, 0.285, 0.26])
    cx.axhspan(1 / 1.5, 1.5, color='#eef0f3', lw=0, zorder=0); cx.axhline(1, color=sd.MUTED, lw=0.5, ls=(0, (4, 2)), zorder=1)
    rng = np.random.default_rng(3)
    MSHAPE = ['o', 's', '^', 'D']                 # COI, Cytb, 12S, 16S
    for i, c in enumerate(sd.CODES):
        v = rel[c].dropna(); x = i + rng.uniform(-0.26, 0.26, len(v))
        for n, xi in zip(v.index, x):
            mk = n in MARK
            cx.plot(xi if not mk else i + (MARK.index(n) - 1.5) * 0.15, v[n], MSHAPE[MARK.index(n)] if mk else 'o', ms=4.2 if mk else 2.8,
                    mfc=FILL[gtype[n]] if not mk else sd.COLOUR[c], mec=sd.INK if mk else '#6b7480', mew=0.8 if mk else 0.3, zorder=4 if mk else 3)
    cx.set_yscale('log'); cx.set_ylim(0.3, 3.3); cx.set_yticks([1 / 3, 0.5, 1, 2, 3]); cx.set_yticklabels(['0.33', '0.5', '1', '2', '3']); cx.minorticks_off()
    cx.set_xlim(-0.55, len(sd.CODES) - 0.45); cx.set_xticks(range(len(sd.CODES))); cx.set_xticklabels([sd.NAME[c] for c in sd.CODES], fontsize=7, fontweight='bold', rotation=40, ha='right', rotation_mode='anchor')
    for t, c in zip(cx.get_xticklabels(), sd.CODES): t.set_color(sd.COLOUR[c])
    cx.tick_params(axis='x', length=0)
    cx.set_ylabel('Gene read density\n(× sample mean)')
    for k, (lab_, mk_) in enumerate(zip(['COI', 'Cytb', '12S', '16S'], MSHAPE)):
        cx.plot(0.04 + 0.2 * k, 0.94, mk_, transform=cx.transAxes, ms=3.6, mfc='white', mec=sd.INK, mew=0.8, clip_on=False)
        cx.text(0.065 + 0.2 * k, 0.94, lab_, transform=cx.transAxes, fontsize=7, color=sd.INK, va='center')
    sd.clean_axes(cx)
    fig.text(0.012, 0.945, 'a', fontsize=10, fontweight='bold')
    fig.text(0.615, 0.945, 'b', fontsize=10, fontweight='bold')
    fig.text(0.615, 0.50, 'c', fontsize=10, fontweight='bold')
    v = rel.to_numpy(float); v = v[~np.isnan(v)]
    sd.save(fig, out)
    print(f'length vs share r = {r:.3f}; within 1.5-fold {(abs(np.log(v)) <= np.log(1.5)).mean():.1%}; markers {rel.loc[MARK].min().min():.2f}-{rel.loc[MARK].max().max():.2f} ->', out)


if __name__ == '__main__':
    main()
