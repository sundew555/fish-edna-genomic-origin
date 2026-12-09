#!/usr/bin/env python3
"""Convert a mapped-reads BAM into a compact per-alignment table for down-sampling.

For every alignment: the global index of the first and last 1-kb bin it overlaps (the bins of
REF/bins.bed, numbered in file order) and a 64-bit hash of the read name with the /1 /2 suffix
removed, so both mates of a pair (and a read whose mate was dropped by trimming) are kept or
dropped together.  Alignments on the mitogenome (type mito in REF/seq_info.tsv) are also kept
with their exact coordinates, for per-gene counts.  Counting alignments per bin from this table reproduces
`bedtools coverage -a bins.bed -b BAM -counts` exactly (checked with --check).

usage: bam_to_reads.py BAM REF_DIR OUT.npz [--check BIN_COUNTS.tsv]
"""
import argparse
import subprocess
import sys

import numpy as np
import pandas as pd


def bin_offsets(ref):
    bins = pd.read_csv(f'{ref}/bins.bed', sep='\t', header=None, names=['id', 'start', 'end'])
    size = int(open(f'{ref}/bin_size.txt').read().split()[0]) if _exists(f'{ref}/bin_size.txt') else \
        int((bins.end - bins.start).mode()[0])
    first = bins.groupby('id', sort=False).cumcount() == 0
    offset = dict(zip(bins.id[first], np.flatnonzero(first.values)))
    nbins = bins.groupby('id', sort=False).size().to_dict()
    return bins, size, offset, nbins


def _exists(p):
    try:
        open(p).close()
        return True
    except OSError:
        return False


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('bam'); ap.add_argument('ref'); ap.add_argument('out')
    ap.add_argument('--check', help='bin_counts.tsv from bedtools to compare against')
    a = ap.parse_args()

    bins, size, offset, nbins = bin_offsets(a.ref)
    info = pd.read_csv(f'{a.ref}/seq_info.tsv', sep='\t')
    mt_id = info.id[info.type == 'mito'].iloc[0] if (info.type == 'mito').any() else None
    p = subprocess.Popen(['bedtools', 'bamtobed', '-i', a.bam], stdout=subprocess.PIPE, text=True)
    lo, hi, h, ms, me, mh = [], [], [], [], [], []
    for chunk in pd.read_csv(p.stdout, sep='\t', header=None, usecols=[0, 1, 2, 3],
                             names=['id', 'start', 'end', 'name'], chunksize=5_000_000,
                             dtype={'id': str, 'start': np.int64, 'end': np.int64, 'name': str}):
        chunk = chunk[chunk.id.isin(offset)]
        off = chunk.id.map(offset).to_numpy(np.int64)
        last = chunk.id.map(nbins).to_numpy(np.int64) - 1
        b0 = np.minimum(chunk.start.to_numpy() // size, last)
        b1 = np.minimum((chunk.end.to_numpy() - 1) // size, last)
        lo.append(off + b0); hi.append(off + b1)
        names = chunk.name.str.replace(r'/[12]$', '', regex=True)
        hh = pd.util.hash_pandas_object(names, index=False).to_numpy(np.uint64)
        h.append(hh)
        mt = (chunk.id == mt_id).to_numpy()
        ms.append(chunk.start.to_numpy()[mt]); me.append(chunk.end.to_numpy()[mt]); mh.append(hh[mt])
    if p.wait() != 0:
        sys.exit('bedtools bamtobed failed')
    lo, hi, h = np.concatenate(lo), np.concatenate(hi), np.concatenate(h)
    np.savez(a.out, lo=lo.astype(np.int32), hi=hi.astype(np.int32), h=h, nbins=len(bins),
             mt_start=np.concatenate(ms), mt_end=np.concatenate(me), mt_h=np.concatenate(mh))
    print(f'{len(lo):,} alignments, {int((hi > lo).sum()):,} spanning two bins -> {a.out}')

    if a.check:
        counts = np.bincount(lo, minlength=len(bins)) + np.bincount(hi[hi > lo], minlength=len(bins))
        ref = pd.read_csv(a.check, sep='\t', header=None).iloc[:, 3].to_numpy()
        same = np.array_equal(counts, ref)
        print('identical to bedtools coverage -counts:', same)
        if not same:
            sys.exit(f'{int((counts != ref).sum())} bins differ')


if __name__ == '__main__':
    main()
