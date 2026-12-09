#!/usr/bin/env python3
"""Stage 1 report: acceptance checks, summary table and one summary figure.

Checks
  A recovery: share of the reads in the hotspot bins (>= 50x) that overlap a kept T = 50 peak (>= 0.95)
  B named loci of the manuscript each form one or a few loci of the expected class
  C purity distribution; peaks with purity < 0.5 are listed for stage 2
  D read shares by class among peaks denser than the mitogenome, against the bin shares of the manuscript
    (Figure 4b; above_mito_summary.tsv); differences > 5 percentage points are flagged
  E stability of the named loci across peak thresholds T = 20, 50, 100

usage: stage1_report.py PEAK_ROOT above_mito_summary.tsv OUT_DIR
"""
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))                 # working copy: scripts/
sys.path.insert(0, os.path.join(HERE, '..', '..', 'figures'))   # repository: figures/
import species_data as sd  # noqa: E402

CODES = ['CC', 'CI', 'MP', 'JY', 'PP']
CLASSES = ['rDNA45', 'rDNA5S', 'satellite', 'smallRNA', 'TE', 'none']
COL = {'rDNA45': '#0072B2', 'rDNA5S': '#56B4E9', 'satellite': '#E69F00', 'smallRNA': '#009E73', 'TE': '#CC79A7',
       'none': '#bdbdbd', 'protein': '#D55E00'}
LABEL = {'rDNA45': '45S rDNA', 'rDNA5S': '5S rDNA', 'satellite': 'Satellite DNA', 'smallRNA': 'tRNA / snRNA gene',
         'TE': 'Transposable element', 'none': 'No annotation'}
# sample, chromosome label, start, end (bp), expected class, description
NAMED = [('CC', 'B13', 0, 90000, 'rDNA45', '45S rDNA array, start of B13'),
         ('PP', '10', 0, 50000, 'rDNA45', '45S rDNA array, start of chr 10'),
         ('JY', '47', 15240000, 15275000, 'rDNA5S', '5S rDNA cluster, chr 47'),
         ('JY', '36', 3270000, 3295000, 'satellite', '263-bp satellite, chr 36'),
         ('MP', '1', 51090000, 51160000, 'rDNA5S', '5S rDNA array, distal chr 1'),
         ('CI', '3', 48970000, 48990000, 'rDNA5S', '5S rDNA array, chr 3')]


def main():
    root, old_file, out = sys.argv[1:4]
    os.makedirs(out, exist_ok=True)
    lines = ['# Stage 1 report: peaks in place of 1-kb bins', '']
    rec, summ, pur = [], [], {}
    for c in CODES:
        d = f'{root}/{c}'
        rec.append(pd.read_csv(f'{d}/recovery.tsv', sep='\t'))
        summ.append(pd.read_csv(f'{d}/summary.tsv', sep='\t'))
        pur[c] = pd.read_csv(f'{d}/peak_purity.tsv', sep='\t', dtype={'chrom': str})
    rec, summ = pd.concat(rec), pd.concat(summ)

    # A
    lines += ['## A. Reads of the hotspot bins recovered in peaks (criterion >= 0.95)', '',
              '| Sample | Hotspot bins | Reads in hotspot bins | In kept peaks | Recovery | Kept peaks | Loci | Pass |',
              '|---|---|---|---|---|---|---|---|']
    for r in rec.itertuples():
        lines.append(f'| {r.sample} | {r.hotspot_bins} | {r.reads_in_hotspot_bins:,} | {r.of_which_in_kept_peaks:,} | '
                     f'{r.recovery:.3f} | {r.kept_peaks} | {r.loci} | {"yes" if r.recovery >= 0.95 else "NO"} |')
    # B and E
    lines += ['', '## B, E. Named loci of the manuscript (T = 50 peaks; peak counts at T = 20 / 50 / 100)', '',
              '| Sample | Locus | Expected | Peaks | Loci | Reads | Class by reads | Purity (read-weighted) | Peaks T20/T50/T100 | Pass |',
              '|---|---|---|---|---|---|---|---|---|---|']
    for code, chrom, s, e, exp, desc in NAMED:
        p = pur[code]
        m = p[(p.chrom.astype(str) == chrom) & (p.end > s) & (p.start < e)]
        if m.empty:
            lines.append(f'| {code} | {desc} | {exp} | 0 | 0 | 0 | none | | | NO |'); continue
        cls = m.groupby('class').reads.sum().idxmax()
        pw = float(np.average(m.purity, weights=m.reads))
        nT = []
        for T in (20, 50, 100):
            q = pd.read_csv(f'{root}/{code}/peaks_T{T}.tsv', sep='\t', dtype={'chrom': str})
            nT.append(int(((q.chrom.astype(str) == chrom) & (q.end > s) & (q.start < e)).sum()))
        lines.append(f'| {code} | {desc} | {exp} | {len(m)} | {m.locus.nunique()} | {m.reads.sum():,} | {cls} | {pw:.2f} | '
                     f'{"/".join(map(str, nT))} | {"yes" if cls == exp else "NO"} |')
    # C
    lines += ['', '## C. Purity (share of a peak\'s aligned bases on its assigned class)', '',
              '| Sample | Kept peaks | Read-weighted mean purity | Reads in peaks with purity >= 0.5 | Reads in unannotated peaks | Peaks with purity < 0.5 |',
              '|---|---|---|---|---|---|']
    low = []
    for c in CODES:
        p, s_ = pur[c], summ[summ['sample'] == c].iloc[0]
        lp = p[p.purity < 0.5]
        low.append(lp.assign(sample=c))
        lines.append(f'| {c} | {len(p)} | {s_.purity_median_readweighted:.2f} | {s_["reads_in_peaks_purity_ge_0.5"]:.2f} | '
                     f'{s_.reads_in_unannotated_peaks:.2f} | {len(lp)} |')
    pd.concat(low).sort_values('reads', ascending=False).to_csv(f'{out}/low_purity_peaks.tsv', sep='\t', index=False)
    # D
    old = pd.read_csv(old_file, sep='\t', header=[0, 1], index_col=0)
    sh = old['read_share_pct']
    lines += ['', '## D. Read shares (%) among peaks denser than the mitogenome vs. bins in the manuscript (Figure 4b)', '',
              '| Sample | Class | Bins (manuscript) | Peaks (stage 1) | Difference | Flag |', '|---|---|---|---|---|---|']
    flags = 0
    rows = []
    for c in CODES:
        s_ = summ[summ['sample'] == c].iloc[0]
        for k in CLASSES:
            o = float(sh.loc[c, k]) if k in sh.columns else 0.0
            n = 100 * float(s_[f'above_mito_reads_{k}']) if not pd.isna(s_[f'above_mito_reads_{k}']) else np.nan
            dif = n - o
            f = abs(dif) > 5
            flags += f
            rows.append((c, k, o, n))
            lines.append(f'| {c} | {LABEL[k]} | {o:.1f} | {n:.1f} | {dif:+.1f} | {"> 5 pp" if f else ""} |')
    lines += ['', f'Classes differing by more than 5 percentage points: {flags} of {len(CODES) * len(CLASSES)}.', '']
    lines += ['Bin-level agreement of the class of each bin denser than the mitogenome with the class of the peaks it overlaps:', '',
              '| Sample | Bins | In a peak | Same class |', '|---|---|---|---|']
    for r in summ.itertuples():
        lines.append(f'| {r.sample} | {r.above_mito_bins} | {r.bins_in_a_peak} | {r.bin_class_agreement:.2f} |')
    open(f'{out}/stage1_report.md', 'w').write('\n'.join(lines) + '\n')
    summ.to_csv(f'{out}/stage1_summary.tsv', sep='\t', index=False)
    rec.to_csv(f'{out}/stage1_recovery.tsv', sep='\t', index=False)

    # figure: (a) class shares, bins vs peaks; (b) purity distribution (read-weighted)
    sd.style(plt)
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.0, 2.8), gridspec_kw={'width_ratios': [1.3, 1]})
    fig.subplots_adjust(left=0.1, right=0.98, top=0.8, bottom=0.17, wspace=0.35)
    r = pd.DataFrame(rows, columns=['sample', 'class', 'bins', 'peaks'])
    y = 0
    ticks, labels = [], []
    for c in CODES[::-1]:
        for kind, yy in (('peaks', y), ('bins', y + 0.42)):
            left = 0
            for k in CLASSES:
                v = float(r[(r['sample'] == c) & (r['class'] == k)][kind].iloc[0])
                v = 0 if np.isnan(v) else v
                a.barh(yy, v, left=left, height=0.36, color=COL[k], lw=0)
                left += v
            a.text(101, yy, 'peaks' if kind == 'peaks' else 'bins', fontsize=5.5, va='center', color=sd.MUTED)
        ticks.append(y + 0.21); labels.append(sd.NAME[c]); y += 1.25
    a.set_yticks(ticks); a.set_yticklabels(labels); a.tick_params(axis='y', length=0); a.spines['left'].set_visible(False)
    a.set_xlim(0, 100); a.set_xlabel('Share of reads in regions denser than the mitogenome (%)')
    sd.panel_letter(a, 'a', x=-0.3)
    for k, c in enumerate(CODES):
        p = pur[c].sort_values('purity')
        cw = np.cumsum(p.reads) / p.reads.sum()
        b.step(p.purity, cw, where='post', color=sd.COLOUR[c], lw=1.1, label=sd.NAME[c])
    b.axvline(0.5, color=sd.MUTED, lw=0.5, ls=(0, (4, 2)))
    b.set_xlim(0, 1.0); b.set_ylim(0, 1.0); b.set_xlabel('Purity of the peak'); b.set_ylabel('Cumulative share of peak reads')
    b.legend(frameon=False, fontsize=5.8, loc='upper left')
    sd.panel_letter(b, 'b', x=-0.25)
    fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=COL[k]) for k in CLASSES], labels=[LABEL[k] for k in CLASSES],
               loc='upper center', ncol=6, frameon=False, fontsize=5.8, handlelength=1, columnspacing=1.2)
    sd.save(fig, f'{out}/stage1_summary.png')
    print(open(f'{out}/stage1_report.md').read())


if __name__ == '__main__':
    main()
