#!/usr/bin/env python3
"""Reference tables for bam_to_reads.py and depth_metrics.py, rebuilt without the genome FASTA.

bins.bed: consecutive 1-kb bins of every sequence in the BAM header, in header order.
seq_info.tsv: id, label, type, length; label and type (chromosome / mito) are taken from the published
bin-count table, every other sequence is 'unplaced'.
usage: figdata_ref.py BAM BIN_COUNTS.tsv.gz OUT_DIR
"""
import os, subprocess, sys
import pandas as pd

bam, counts, out = sys.argv[1:4]
os.makedirs(out, exist_ok=True)
hdr = subprocess.run(['samtools', 'view', '-H', bam], capture_output=True, text=True, check=True).stdout
seqs = [(f[1][3:], int(f[2][3:])) for f in (l.split('\t') for l in hdr.split('\n') if l.startswith('@SQ'))]
c = pd.read_csv(counts, sep='\t', dtype={'chromosome': str})
lab = c.drop_duplicates('sequence').set_index('sequence')[['chromosome', 'type']]
with open(f'{out}/bins.bed', 'w') as f:
    for i, L in seqs:
        for s in range(0, L, 1000):
            f.write(f'{i}\t{s}\t{min(s + 1000, L)}\n')
rows = [(i, lab.chromosome.get(i, i), lab.type.get(i, 'unplaced'), L) for i, L in seqs]
pd.DataFrame(rows, columns=['id', 'label', 'type', 'length']).to_csv(f'{out}/seq_info.tsv', sep='\t', index=False)
open(f'{out}/bin_size.txt', 'w').write('1000\n')
print(out, len(seqs), 'sequences;', sum(r[2] == 'chromosome' for r in rows), 'chromosomes;', sum(r[2] == 'mito' for r in rows), 'mito')
