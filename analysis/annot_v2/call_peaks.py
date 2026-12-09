#!/usr/bin/env python3
"""Stage 1 of the annotation upgrade: call coverage peaks in place of fixed 1-kb bins.

Per-base coverage is computed only in candidate windows: nuclear 1-kb bins with at least WIN_FOLD times the
mean nuclear bin count, extended by FLANK on each side and merged. Coverage is expressed relative to the
mean nuclear per-base coverage (mapped alignments on the chromosomes x mean aligned length / chromosome
length). A peak is a run of bases at or above T times that mean; runs closer than GAP bp are merged and
runs shorter than MINLEN are dropped. Peaks are called at T = 20, 50 and 100.

Outputs in OUT_DIR:
  windows.bed                 candidate windows
  peaks_T{20,50,100}.tsv      one row per peak (coordinates in 0-based half-open BED convention)
  peaks_T50.bed               BED of the T = 50 peaks (input of the read counting and annotation steps)
  coverage_stats.tsv          mean nuclear and mitochondrial per-base coverage used for the scaling

usage: call_peaks.py CODE BAM BIN_COUNTS.tsv.gz OUT_DIR [THREADS]
Writes each output to .tmp and renames it; a DONE file marks completion, and a rerun exits if it exists.
"""
import os
import subprocess
import sys

import numpy as np
import pandas as pd

WIN_FOLD, FLANK, GAP, MINLEN = 20, 5000, 200, 50
THRESHOLDS = (20, 50, 100)
SAMTOOLS = os.environ.get('SAMTOOLS', 'samtools')


def run(cmd, **kw):
    return subprocess.run(cmd, check=True, **kw)


def write_tsv(df, path):
    df.to_csv(path + '.tmp', sep='\t', index=False)
    os.replace(path + '.tmp', path)


def merge(iv):
    """merge sorted (start, end) intervals that overlap or touch"""
    out = []
    for s, e in iv:
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def runs_above(cov, thr):
    """(start, end) of runs where cov >= thr, gaps < GAP merged, runs < MINLEN dropped (0-based, half-open)"""
    m = np.r_[False, cov >= thr, False]
    d = np.diff(m.astype(np.int8))
    starts, ends = np.flatnonzero(d == 1), np.flatnonzero(d == -1)
    out = []
    for s, e in zip(starts, ends):
        if out and s - out[-1][1] < GAP:
            out[-1][1] = e
        else:
            out.append([s, e])
    return [(s, e) for s, e in out if e - s >= MINLEN]


def main():
    code, bam, counts, out = sys.argv[1:5]
    threads = sys.argv[5] if len(sys.argv) > 5 else '8'
    os.makedirs(out, exist_ok=True)
    if os.path.exists(f'{out}/DONE'):
        print(code, 'already done'); return
    b = pd.read_csv(counts, sep='\t', dtype={'chromosome': str})
    nuc = b[b.type == 'chromosome']
    mito_id = b.loc[b.type == 'mito', 'sequence'].iloc[0]
    mito_len = int(b.loc[b.type == 'mito', 'end'].max())
    chrom_len = nuc.groupby('sequence').end.max()
    mean_bin = nuc.reads.mean()

    # candidate windows
    hot = nuc[nuc.reads >= WIN_FOLD * mean_bin]
    iv = {}
    for sid, g in hot.groupby('sequence', sort=False):
        L = int(chrom_len[sid])
        iv[sid] = merge(sorted((max(0, s - FLANK), min(L, e + FLANK)) for s, e in zip(g.start, g.end)))
    win = pd.DataFrame([(sid, s, e) for sid, v in iv.items() for s, e in v], columns=['id', 'start', 'end'])
    win_mito = pd.concat([win, pd.DataFrame([[mito_id, 0, mito_len]], columns=['id', 'start', 'end'])])
    win_mito.to_csv(f'{out}/windows.bed.tmp', sep='\t', header=False, index=False)
    os.replace(f'{out}/windows.bed.tmp', f'{out}/windows.bed')
    print(f'{code}: {len(hot)} bins >= {WIN_FOLD}x -> {len(win)} windows, {(win.end - win.start).sum() / 1e6:.2f} Mb', flush=True)

    # mean nuclear per-base coverage: alignments on chromosomes x mean aligned length / chromosome length
    idx = run([SAMTOOLS, 'idxstats', bam], capture_output=True, text=True).stdout
    idx = pd.read_csv(pd.io.common.StringIO(idx), sep='\t', header=None, names=['id', 'len', 'mapped', 'unmapped'])
    n_nuc = idx[idx.id.isin(chrom_len.index)].mapped.sum()
    p = subprocess.Popen([SAMTOOLS, 'view', '-F', '0x904', bam], stdout=subprocess.PIPE, text=True)
    lens = []
    for line in p.stdout:
        f = line.split('\t', 6)
        if f[2] in chrom_len.index:
            cig = f[5]; n = 0; num = ''
            for ch in cig:
                if ch.isdigit():
                    num += ch
                else:
                    if ch in 'MDN=X':
                        n += int(num)
                    num = ''
            lens.append(n)
            if len(lens) >= 200000:
                break
    p.kill()
    mean_aln = float(np.mean(lens))
    mean_cov = n_nuc * mean_aln / chrom_len.sum()

    # per-base coverage in the windows (index-based extraction of the window reads first)
    sub = f'{out}/windows.bam'
    if not os.path.exists(sub):
        run([SAMTOOLS, 'view', '-@', threads, '-M', '-L', f'{out}/windows.bed', '-b', '-o', sub + '.tmp', bam])
        os.replace(sub + '.tmp', sub)
        run([SAMTOOLS, 'index', sub])
    dep = run([SAMTOOLS, 'depth', '-a', '-b', f'{out}/windows.bed', sub], capture_output=True, text=True).stdout
    d = pd.read_csv(pd.io.common.StringIO(dep), sep='\t', header=None, names=['id', 'pos', 'cov'])
    mito_cov = d.loc[d.id == mito_id, 'cov'].mean()
    stats = pd.DataFrame([{'sample': code, 'mapped_on_chromosomes': n_nuc, 'mean_aligned_length': round(mean_aln, 1),
                           'chromosome_length': int(chrom_len.sum()), 'mean_nuclear_coverage': mean_cov,
                           'mean_mito_coverage': mito_cov, 'mito_fold': mito_cov / mean_cov,
                           'mean_reads_per_bin': mean_bin, 'n_windows': len(win)}])
    write_tsv(stats, f'{out}/coverage_stats.tsv')
    print(stats.T.to_string(header=False), flush=True)

    label = b.drop_duplicates('sequence').set_index('sequence').chromosome
    d = d[d.id != mito_id]
    for T in THRESHOLDS:
        rows = []
        for sid, g in d.groupby('id', sort=False):
            pos = g.pos.to_numpy() - 1                               # 0-based
            cov = g['cov'].to_numpy() / mean_cov
            # windows of one sequence are concatenated: split at discontinuities
            brk = np.flatnonzero(np.diff(pos) != 1) + 1
            for P, C in zip(np.split(pos, brk), np.split(cov, brk)):
                for s, e in runs_above(C, T):
                    seg = C[s:e]
                    rows.append({'sample': code, 'id': sid, 'chrom': label.get(sid, sid), 'start': int(P[s]), 'end': int(P[e - 1]) + 1,
                                 'length': int(e - s), 'mean_fold': seg.mean(), 'max_fold': seg.max(),
                                 'mean_vs_mito': seg.mean() * mean_cov / mito_cov})
        pk = pd.DataFrame(rows, columns=['sample', 'id', 'chrom', 'start', 'end', 'length', 'mean_fold', 'max_fold', 'mean_vs_mito'])
        pk = pk.sort_values('mean_fold', ascending=False).reset_index(drop=True)
        pk.insert(1, 'peak', [f'{code}_T{T}_{i + 1:04d}' for i in range(len(pk))])
        write_tsv(pk.round(4), f'{out}/peaks_T{T}.tsv')
        if T == 50:
            pk.sort_values(['id', 'start'])[['id', 'start', 'end', 'peak']].to_csv(f'{out}/peaks_T50.bed.tmp', sep='\t', header=False, index=False)
            os.replace(f'{out}/peaks_T50.bed.tmp', f'{out}/peaks_T50.bed')
        print(f'{code} T={T}: {len(pk)} peaks, {pk.length.sum() / 1e3:.1f} kb, {int((pk.mean_vs_mito > 1).sum())} above the mitogenome', flush=True)
    open(f'{out}/DONE', 'w').close()


if __name__ == '__main__':
    main()
