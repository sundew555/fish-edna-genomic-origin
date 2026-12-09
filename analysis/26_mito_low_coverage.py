#!/usr/bin/env python3
"""线粒体基因组上低覆盖区段的成因核查（正文 3.4、Text S3、Figure 3a）。

对每个物种"只比对线粒体"的 BAM：算逐碱基覆盖度的滑动均值（相对中位数），找出低于 0.6 倍中位数、
长度 >= 60 bp 的区段（两端各 400 bp 因环状分子被切开而不计），报告其所在基因、区段内 reads 的
错配率（NM / 比对长度）相对全基因组中位水平的倍数，以及参考序列的 GC 含量。
错配率明显偏高说明样本与参考记录在该处有序列差异；不偏高则不能用序列差异解释。

usage: 26_mito_low_coverage.py [MITO_DIR]   (default: $EDNA_DATA/mito; needs samtools in PATH)
"""
import os, subprocess, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
D = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.environ.get('EDNA_DATA', os.path.expanduser('~/work/edna_revision_2612/figdata')), 'mito')
WINDOW = {'CC': 301, 'CI': 301, 'MP': 501, 'JY': 101, 'PP': 101}     # as in Figure 3a
out = []
for code, w in WINDOW.items():
    genes = pd.read_csv(f'{D}/{code}.tsv', sep='\t')
    seq = ''.join(l.strip() for l in open(f'{D}/{code}/mito.fa') if not l.startswith('>')).upper(); L = len(seq)
    cov, nm = np.zeros(L + 1), np.zeros(L + 1)
    p = subprocess.Popen(['samtools', 'view', '-F', '4', f'{D}/{code}/{code}.mito.bam'], stdout=subprocess.PIPE, text=True)
    for l in p.stdout:
        f = l.split('\t'); s = int(f[3]) - 1; n = 0; num = ''
        for ch in f[5]:
            if ch.isdigit(): num += ch
            else:
                if ch in 'MDN=X': n += int(num)
                num = ''
        e = min(s + n, L); x = next(int(t[5:]) for t in f[11:] if t.startswith('NM:i:')) / n
        cov[s] += 1; cov[e] -= 1; nm[s] += x; nm[e] -= x
    cov, nm = np.cumsum(cov)[:L], np.cumsum(nm)[:L]; k = np.ones(w) / w
    rel = np.convolve(cov / np.median(cov[1000:-1000]), k, 'same')
    mm = np.convolve(nm, k, 'same') / np.maximum(np.convolve(cov, k, 'same'), 1e-9); base = np.median(mm[1000:-1000])
    gc = np.convolve(np.array([c in 'GC' for c in seq], float), np.ones(301) / 301, 'same')
    out.append(f'== {code}: length {L}, median coverage {np.median(cov):.0f}, median mismatches per aligned base {base:.4f}, window {w} bp')
    low = rel < 0.6; low[:400] = False; low[-400:] = False; idx = np.where(low)[0]
    for r in (np.split(idx, np.where(np.diff(idx) > 1)[0] + 1) if len(idx) else []):
        a, b = r[0], r[-1]
        if b - a < 60: continue
        g = ','.join(genes[(genes.start <= b) & (genes.end >= a)].gene.astype(str))
        out.append(f'  {a + 1}-{b + 1} ({b - a + 1} bp; {g}): minimum {rel[a:b + 1].min():.2f}x median coverage, mismatches {mm[a:b + 1].mean() / base:.1f}x, GC {gc[a:b + 1].mean():.2f}')
open(os.path.join(HERE, '../results/mito_low_coverage.txt'), 'w').write('\n'.join(out) + '\n'); print('\n'.join(out))
