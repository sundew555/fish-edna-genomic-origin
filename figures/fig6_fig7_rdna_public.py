"""Figures 6 and 7 of the Molecular Ecology version.

Figure 6: assembly-independent 45S rDNA quantification, the Carassius replicate and the zebrafish tissue baseline.
Figure 7: ITS / mitogenome read-density ratio in public shotgun metagenomes of fish-rearing waters.
Inputs: ../results/{rdna_unit_quant.txt, rdna_mini_zebrafish_salmon.txt, crucian_replicate_hot_bins.tsv, public_per_sample_all.tsv}
usage: fig6_fig7_rdna_public.py [OUTDIR]   (default: figures/out)
"""
import os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, '..', 'results')
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, 'out')
import species_data as sd   # shared Nature-family style, palette and PNG + PDF export
INK, MUTED = sd.INK, sd.MUTED
# code: (label, colour, marker, filled)
LIB = {'CC': ('Common carp', '#0072B2', 'o', True), 'CI': ('Grass carp', '#D55E00', 's', True), 'MP': ('Black carp', '#009E73', '^', True),
       'JY': ('Crucian carp', '#E69F00', 'D', True), 'CA60': ('Gibel carp', '#B07A00', 'p', True),
       'PP': ('Rosy bitterling', '#CC79A7', 'v', True), 'ZF_Water': ('Zebrafish, tank water', '#56B4E9', 'h', True),
       'Salmon_RAS': ('Atlantic salmon, public RAS water', '#4d4d4d', 's', True), 'ZF_Skin': ('Zebrafish, skin tissue', '#56B4E9', 'h', False)}
ORDER = ['PP', 'CC', 'Salmon_RAS', 'JY', 'MP', 'CA60', 'CI', 'ZF_Water', 'ZF_Skin']


def style():
    sd.style(plt)


def clean(ax):
    for s in ('top', 'right'): ax.spines[s].set_visible(False)


def letter(ax, t, x=-0.16, y=1.03):
    ax.text(x, y, t, transform=ax.transAxes, fontsize=10, fontweight='bold', color=INK, va='bottom')


def load_units():
    """per library: mito/nuclear, list of (x_mito, x_nuclear) over the segments of the main 45S unit"""
    d = {}
    for fn in ('rdna_unit_quant.txt', 'rdna_mini_zebrafish_salmon.txt'):
        for l in open(os.path.join(RES, fn)):
            f = l.rstrip('\n').split('\t')
            if f[0] not in LIB: continue
            if 'mito/nuclear' in f:
                d.setdefault(f[0], {'seg': []})['mn'] = float(f[f.index('mito_mean_depth') + 1]) / float(f[f.index('nuclear_mean_depth') + 1])
            elif f[1] not in ('segment', 'unit'):
                if f[1].startswith('rDNA45S'):
                    if f[1] == 'rDNA45S_B': continue
                    f = [f[0]] + f[2:]
                d[f[0]]['seg'].append((float(f[5]), float(f[6])))
    return d


def plain(ax, axis='x', ticks=None):
    """log axis with plain tick labels (1, 10, 1,000) as in the other figures"""
    from matplotlib.ticker import FuncFormatter, NullFormatter
    ax_ = ax.xaxis if axis == 'x' else ax.yaxis
    if ticks is not None: (ax.set_xticks if axis == 'x' else ax.set_yticks)(ticks)
    ax_.set_major_formatter(FuncFormatter(lambda v, _: ('%g' % v) if v < 1000 else format(int(round(v)), ',')))
    ax_.set_minor_formatter(NullFormatter())


def fig6():
    u = load_units(); style()
    fig = plt.figure(figsize=(7.0, 5.5))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.12, 1], width_ratios=[1, 1.08], hspace=0.42, wspace=0.36, left=0.205, right=0.985, top=0.955, bottom=0.085)
    med = {c: tuple(np.median([s[k] for s in u[c]['seg']]) for k in (0, 1)) for c in ORDER}
    # a: 45S rDNA unit against the mitogenome, libraries ordered by the ratio; tissue baseline below the rule
    a = fig.add_subplot(gs[0, 0])
    order = sorted([c for c in ORDER if c != 'ZF_Skin'], key=lambda c: -med[c][0]) + ['ZF_Skin']
    n = len(order)
    a.axvspan(1, 80, color='#0072B2', alpha=0.05, lw=0, zorder=0)
    for i, c in enumerate(order):
        v = np.array([s[0] for s in u[c]['seg']]); lab, col, mk, fill = LIB[c]; y = n - 1 - i - (0.35 if c == 'ZF_Skin' else 0)
        a.plot([v.min(), v.max()], [y, y], color=col, lw=2.6, solid_capstyle='round', alpha=0.35, zorder=2)
        a.plot(np.median(v), y, mk, color=col, mfc=col if fill else 'white', ms=5, mew=0.9, zorder=3)
        short = {'ZF_Water': 'Zebrafish, water', 'Salmon_RAS': 'Atlantic salmon, RAS', 'ZF_Skin': 'Zebrafish, skin'}.get(c, lab)
        a.text(-0.04, y, short, transform=a.get_yaxis_transform(), ha='right', va='center', fontsize=7.5, fontweight='bold', color=col)
    a.axhline(0.33, color=MUTED, lw=0.4, ls=':')
    a.axvline(1, color=INK, lw=0.5, ls=(0, (4, 2)), zorder=1)
    a.text(1.08, n - 0.42, 'rDNA deeper  →', fontsize=7, color='#0072B2', va='bottom', ha='left')
    a.set_xscale('log'); a.set_xlim(0.6, 80); plain(a, 'x', [1, 3, 10, 30]); a.minorticks_off()
    a.set_ylim(-0.95, n - 0.1); a.set_yticks([]); a.spines['left'].set_visible(False); clean(a)
    a.set_xlabel('45S rDNA depth / mitogenome depth')
    letter(a, 'a', x=-0.58)
    # b: the two terms of the ratio. x, enrichment of the mitogenome; y, rDNA copy number; diagonals, equal ratios
    b = fig.add_subplot(gs[0, 1])
    lo, hi = 15, 6000
    b.fill_between([lo, hi], [lo, hi], [hi, hi], color='#0072B2', alpha=0.05, lw=0, zorder=0)
    for k, ls in ((1, (0, (4, 2))), (10, (0, (1, 2))), (0.1, (0, (1, 2)))):
        b.plot([lo, hi], [lo * k, hi * k], color=INK if k == 1 else MUTED, lw=0.5 if k == 1 else 0.4, ls=ls, zorder=1)
    for txt, x, y in (('1 : 1', 80, 80), ('10 : 1', 26, 260), ('1 : 10', 1250, 125)):
        b.text(x, y * 1.12, txt, rotation=42, rotation_mode='anchor', fontsize=7, color=MUTED, ha='center', va='bottom', clip_on=True)
    b.plot([u['ZF_Skin']['mn'], u['ZF_Water']['mn']], [med['ZF_Skin'][1], med['ZF_Water'][1]], color='#56B4E9', lw=0.8, zorder=2)
    b.annotate('', xy=(u['ZF_Water']['mn'] * 0.86, med['ZF_Water'][1]), xytext=(u['ZF_Skin']['mn'] * 1.18, med['ZF_Skin'][1]),
               arrowprops=dict(arrowstyle='-|>', color='#56B4E9', lw=0.8, mutation_scale=6, shrinkA=0, shrinkB=0), zorder=2)
    OFF = {'CC': (1.22, 1.0, 'left'), 'CI': (0.82, 1.0, 'right'), 'MP': (1.0, 0.62, 'center'), 'JY': (0.82, 1.0, 'right'), 'CA60': (1.0, 1.42, 'center'),
           'PP': (1.0, 1.42, 'center'), 'ZF_Water': (1.2, 0.7, 'left'), 'ZF_Skin': (1.0, 0.6, 'center'), 'Salmon_RAS': (1.25, 1.0, 'left')}
    SHORT = {'ZF_Water': 'Zebrafish\nwater', 'ZF_Skin': 'Zebrafish\nskin', 'Salmon_RAS': 'Atlantic\nsalmon'}
    for c in ORDER:
        v = np.array([s[1] for s in u[c]['seg']]); lab, col, mk, fill = LIB[c]; x = u[c]['mn']
        b.plot([x, x], [v.min(), v.max()], color=col, lw=2.6, alpha=0.35, solid_capstyle='round', zorder=2)
        b.plot(x, np.median(v), mk, color=col, mfc=col if fill else 'white', ms=5, mew=0.9, zorder=3)
        fx, fy, ha = OFF[c]
        b.text(x * fx, np.median(v) * fy, SHORT.get(c, lab), color=col, fontsize=7, fontweight='bold', ha=ha, va='center', linespacing=0.95)
    b.text(0.03, 0.97, 'rDNA deeper', transform=b.transAxes, fontsize=7, color='#0072B2', va='top', ha='left', linespacing=1.1)
    b.set_xscale('log'); b.set_yscale('log'); b.set_xlim(lo, 2200); b.set_ylim(60, hi)
    plain(b, 'x', [20, 50, 100, 200, 500, 1000]); plain(b, 'y', [100, 200, 500, 1000, 2000, 5000]); b.minorticks_off(); clean(b)
    b.set_xlabel('Mitogenome depth (× mean nuclear depth)'); b.set_ylabel('45S rDNA copies per haploid genome\n(depth × mean nuclear depth)')
    letter(b, 'b', x=-0.24)
    # c: Carassius replicate
    c = fig.add_subplot(gs[1, 0])
    h = pd.read_csv(os.path.join(RES, 'crucian_replicate_hot_bins.tsv'), sep='\t'); h = h[(h.fold_JY > 0) & (h.fold_CA60 > 0)]
    lim = [1.5, 3000]
    for k in (0.5, 2): c.plot(lim, [lim[0] * k, lim[1] * k], color=MUTED, lw=0.4, ls=(0, (1, 2)), zorder=1)
    c.plot(lim, lim, color=INK, lw=0.5, ls=(0, (4, 2)), zorder=1)
    c.scatter(h.fold_JY, h.fold_CA60, s=4, color='#E69F00', alpha=0.45, lw=0, zorder=3, rasterized=True)
    c.set_xscale('log'); c.set_yscale('log'); c.set_xlim(lim); c.set_ylim(lim)
    plain(c, 'x', [3, 10, 30, 100, 300, 1000]); plain(c, 'y', [3, 10, 30, 100, 300, 1000]); c.minorticks_off()
    r = stats.pearsonr(np.log10(h.fold_JY), np.log10(h.fold_CA60))[0]
    c.text(0.05, 0.95, '$r$ = %.2f' % r, transform=c.transAxes, fontsize=7.5, color=INK, va='top')
    c.set_xlabel('Crucian carp, BRD (× mean nuclear bin)'); c.set_ylabel('Gibel carp, BRD (× mean nuclear bin)'); clean(c)
    c.set_aspect('equal', adjustable='box', anchor='C')
    letter(c, 'c', x=-0.58)
    # d: zebrafish tank water against skin tissue, on one scale relative to the nuclear mean:
    #    1-Mb windows and the dense 1-kb bins (read density), the 45S rDNA unit and the mitogenome (depth)
    d = fig.add_subplot(gs[1, 1])
    w = pd.read_csv(os.path.join(RES, 'zebrafish_windows_1Mb.tsv'), sep='\t')
    z = pd.read_csv(os.path.join(RES, 'zebrafish_dense_bins.tsv'), sep='\t')
    rw = np.array([s[1] for s in u['ZF_Water']['seg']]); rs = np.array([s[1] for s in u['ZF_Skin']['seg']])
    lim = [0.2, 600]
    for k in (0.5, 2): d.plot(lim, [lim[0] * k, lim[1] * k], color=MUTED, lw=0.4, ls=(0, (1, 2)), zorder=1)
    d.plot(lim, lim, color=INK, lw=0.5, ls=(0, (4, 2)), zorder=1)
    d.scatter(z.fold_S.clip(lower=lim[0] * 1.15), z.fold_W.clip(lower=lim[0] * 1.15), s=4, marker='s', color='#56B4E9', alpha=0.5, lw=0, zorder=2, rasterized=True)
    d.scatter(w.fold_S, w.fold_W, s=4, color='#6b7280', alpha=0.5, lw=0, zorder=3, rasterized=True)
    d.plot([rs.min(), rs.max()], [np.median(rw)] * 2, color='#0072B2', lw=2.2, alpha=0.35, solid_capstyle='round', zorder=4)
    d.plot([np.median(rs)] * 2, [rw.min(), rw.max()], color='#0072B2', lw=2.2, alpha=0.35, solid_capstyle='round', zorder=4)
    d.plot(np.median(rs), np.median(rw), 'o', color='#0072B2', ms=5.5, mec='white', mew=0.5, zorder=5)
    ms_, mw_ = u['ZF_Skin']['mn'], u['ZF_Water']['mn']
    d.plot([ms_, ms_], [ms_, mw_ * 0.9], color='#1a1a1a', lw=0.7, zorder=4)
    d.plot(ms_, mw_, 'D', color='#1a1a1a', ms=5.5, mec='white', mew=0.5, zorder=5)
    d.text(np.median(rs) * 1.35, np.median(rw), '45S rDNA', color='#0072B2', fontsize=7, fontweight='bold', va='center', ha='left')
    d.text(ms_ * 0.8, mw_, 'Mitogenome', color='#1a1a1a', fontsize=7, fontweight='bold', va='center', ha='right')
    d.text(ms_ * 0.86, (ms_ * mw_) ** 0.5, '%.1f×' % (mw_ / ms_), color='#1a1a1a', fontsize=7, va='center', ha='right', zorder=6, bbox=dict(fc='white', ec='none', pad=0.8))
    d.text(0.97, 0.12, '1-Mb windows', transform=d.transAxes, fontsize=7, color='#4b5563', va='bottom', ha='right')
    d.text(0.97, 0.04, '1-kb bins ≥ 10×', transform=d.transAxes, fontsize=7, color='#2a8fc9', va='bottom', ha='right')
    d.set_xscale('log'); d.set_yscale('log'); d.set_xlim(lim); d.set_ylim(lim)
    plain(d, 'x', [1, 10, 100]); plain(d, 'y', [1, 10, 100]); d.minorticks_off()
    d.set_xlabel('Zebrafish skin tissue (× nuclear mean)'); d.set_ylabel('Zebrafish tank water (× nuclear mean)'); clean(d)
    d.set_aspect('equal', adjustable='box', anchor='C')
    letter(d, 'd', x=-0.24)
    sd.save(fig, os.path.join(OUT, 'Figure6.png')); plt.close(fig)
    print('Figure 6: replicate r(log) = %.3f on %d bins' % (r, len(h)))


def fig7():
    p = pd.read_csv(os.path.join(RES, 'public_per_sample_all.tsv'), sep='\t'); p = p[p.evaluable].copy(); style()
    SYS = {'closed': ('#0072B2', 'Closed rearing\nwater'), 'other': ('#E69F00', 'Other farm\nsamples'), 'open': ('#D55E00', 'Open or flow-\nthrough water')}
    g = p.groupby(['species', 'group', 'system'], sort=False).ratio.median().reset_index()
    g['o'] = g.system.map({'closed': 0, 'other': 1, 'open': 2}); g = g.sort_values(['o', 'ratio'], ascending=[True, False]).reset_index(drop=True)
    floor = 0.012; zero = 0.003; rng = np.random.default_rng(1); n = len(g)
    fig, ax = plt.subplots(figsize=(7.0, 4.4)); fig.subplots_adjust(left=0.40, right=0.855, top=0.93, bottom=0.16)
    # one tinted band per kind of water, named at the right margin
    for k, (col, lab) in SYS.items():
        ys = [n - 1 - i for i in g.index[g.system == k]]
        ax.axhspan(min(ys) - 0.5, max(ys) + 0.5, color=col, alpha=0.07, lw=0, zorder=0)
        ax.text(1.02, (min(ys) + max(ys)) / 2, lab, transform=ax.get_yaxis_transform(), color=col, fontsize=7.5, fontweight='bold',
                va='center', ha='left', linespacing=1.05)
    for i, r in g.iterrows():
        y = n - 1 - i; x = p[(p.species == r.species) & (p.group == r.group)]; col = SYS[r.system][0]
        jit = rng.uniform(-0.24, 0.24, len(x)) if len(x) > 3 else np.linspace(-0.13, 0.13, len(x)) if len(x) > 1 else [0]
        for (_, s), j in zip(x.iterrows(), jit):
            ms = 2.4 + 1.3 * np.log10(min(s.ITS_reads + s.mito_reads, 3000) / 10)      # symbol size grows with the reads counted
            # samples without an ITS read (ratio 0) go to the separate '0' column left of the axis break;
            # the two samples with < 5 mitogenome reads (lower bounds) are drawn like the others and named in the caption
            ax.plot(s.ratio if s.ITS_reads else zero * 10 ** rng.uniform(-0.15, 0.15), y + j, 'o', color=col, ms=ms, alpha=0.8, mec='white', mew=0.3, zorder=3)
        # median (samples without an ITS read count as zero) for groups of three or more; pooled reads for groups of two or more
        if len(x) >= 3:                                # a median of zero sits in the '0' column
            med = x.ratio.median()
            ax.plot([med if med > 0 else zero] * 2, [y - 0.34, y + 0.34], color=INK, lw=1.0, zorder=4, solid_capstyle='butt')
        if len(x) >= 2:
            pooled = (x.ITS_reads.sum() / x.ITS_bp.iloc[0]) / (x.mito_reads.sum() / x.mito_bp.iloc[0])
            ax.plot(pooled if pooled > 0 else zero, y, 'D', color=INK, mfc='white', ms=4.2, mew=0.9, zorder=5)
        # row label: species in bold at the left, rearing system next to the axis
        ax.text(-0.865, y, r.species, transform=ax.get_yaxis_transform(), fontsize=7.5, fontweight='bold', color=INK, va='center', ha='left')
        grp = (r.group[0].lower() + r.group[1:]).replace(' (NO3)', '')     # sample numbers are in the caption / Table S5
        ax.text(-0.02, y, grp, transform=ax.get_yaxis_transform(), fontsize=7, color=MUTED, va='center', ha='right', linespacing=1.0)
    ax.axvline(1, color=INK, lw=0.5, ls=(0, (4, 2)), zorder=2); ax.set_xscale('log'); ax.set_xlim(0.0017, 500)
    ax.set_xticks([zero, 0.01, 0.1, 1, 10, 100]); ax.set_xticklabels(['0', '0.01', '0.1', '1', '10', '100']); ax.minorticks_off()
    # broken axis: the '0' column (samples without an ITS read) is set apart from the log scale
    brk = 0.0058
    ax.axvline(brk, color='white', lw=3.0, zorder=1)
    ax.axvline(brk, color=MUTED, lw=0.4, ls=':', zorder=1)
    ax.spines['bottom'].set_bounds(0.0072, 500)
    ax.plot([0.0019, 0.0047], [0, 0], color=INK, lw=0.8, transform=ax.get_xaxis_transform(), clip_on=False, solid_capstyle='butt')
    for xb in (0.0047, 0.0072):
        ax.plot([xb / 1.04, xb * 1.04], [-0.012, 0.012], color=INK, lw=0.8, transform=ax.get_xaxis_transform(), clip_on=False)
    ax.set_yticks([]); ax.spines['left'].set_visible(False); ax.set_ylim(-0.5, n - 0.5); clean(ax)
    ax.set_xlabel('Read density of the rDNA spacers (ITS) relative to the mitogenome')
    ax.text(0.86, 1.012, 'mitogenome denser  ←', transform=ax.get_xaxis_transform(), fontsize=7, color=MUTED, ha='right', va='bottom')
    ax.text(1.17, 1.012, '→  rDNA spacers denser', transform=ax.get_xaxis_transform(), fontsize=7, color=MUTED, ha='left', va='bottom')
    hd = [Line2D([], [], marker='o', ls='', color=MUTED, mec='white', mew=0.3, ms=2.4, label='10 reads'),
          Line2D([], [], marker='o', ls='', color=MUTED, mec='white', mew=0.3, ms=5.0, label='1,000 reads'),
          Line2D([], [], marker='|', ls='', color=INK, ms=8, mew=1.1, label='Median'),
          Line2D([], [], marker='D', ls='', color=INK, mfc='white', ms=4.2, mew=0.9, label='Pooled reads')]
    fig.legend(handles=hd, loc='lower center', ncol=4, frameon=False, fontsize=7, handletextpad=0.3, columnspacing=1.6, bbox_to_anchor=(0.5, 0.005))
    sd.save(fig, os.path.join(OUT, 'Figure7.png')); plt.close(fig)


if __name__ == '__main__':
    fig6(); fig7()
