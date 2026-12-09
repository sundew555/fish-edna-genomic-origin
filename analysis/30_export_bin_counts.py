#!/usr/bin/env python3
"""Write the 1-kb bin counts of a library in the format of paper/bin_counts (sequence, chromosome, type, start, end,
reads) from the per-sequence tables of 02_bam_mapq_bins.sh (all primary alignments, the first count column).

usage: 30_export_bin_counts.py BINS_DIR SEQ_INFO.tsv|REF.fai MITO_ID OUT.tsv.gz
  SEQ_INFO.tsv  table of prepare_reference.sh (id, label, type, length); with a .fai index instead, the sequences
                other than MITO_ID are taken as chromosomes and numbered in order.
"""
import glob
import os
import sys

import pandas as pd

bins_dir, info_path, mito, out = sys.argv[1:5]
if info_path.endswith('.fai'):
    info = pd.read_csv(info_path, sep='\t', header=None, usecols=[0, 1], names=['id', 'length'])
    chrom = info[info.id != mito].reset_index(drop=True)
    info['label'] = info.id.map(dict(zip(chrom.id, (chrom.index + 1).astype(str)))).fillna('MT')
    info['type'] = ['mito' if i == mito else 'chromosome' for i in info.id]
else:
    info = pd.read_csv(info_path, sep='\t', dtype={'label': str})
    info = info[info.type.isin(['chromosome', 'mito'])]
rows = []
for i, lab, typ, n in zip(info.id, info.label, info.type, info.length):
    f = os.path.join(bins_dir, f'{i}.tsv')
    c = pd.read_csv(f, sep='\t', header=None, usecols=[1, 2], names=['start', 'reads']) if os.path.exists(f) and os.path.getsize(f) else \
        pd.DataFrame({'start': [], 'reads': []})
    b = pd.DataFrame({'start': range(0, int(n), 1000)}).merge(c, on='start', how='left').fillna(0)
    b['end'] = (b.start + 1000).clip(upper=int(n))
    b['sequence'], b['chromosome'], b['type'] = i, lab, typ
    rows.append(b)
t = pd.concat(rows)[['sequence', 'chromosome', 'type', 'start', 'end', 'reads']]
t['reads'] = t.reads.astype(int)
t.to_csv(out, sep='\t', index=False)
print('->', out, len(t), 'bins;', 'mean nuclear', round(t.reads[t.type == 'chromosome'].mean(), 3))
