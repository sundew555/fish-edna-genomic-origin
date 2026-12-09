#!/usr/bin/env python3
"""Make a small synthetic data set for test/run_test.sh: a 3-chromosome genome with one unplaced
scaffold (NCBI-style headers), a mitogenome (FASTA + GenBank), a GFF3 with one rRNA gene and one
protein-coding gene, and 20,000 paired-end reads (150 bp) in which the mitogenome and the rRNA
gene are over-represented and some short fragments carry TruSeq adapter read-through.

usage: make_toy_data.py OUT_DIR
"""
import gzip
import os
import random
import sys

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
rng = random.Random(1)
rand_seq = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
COMP = str.maketrans('ACGT', 'TGCA')
rc = lambda s: s.translate(COMP)[::-1]

chroms = [('NC_900001.1', 'Testus fishii isolate T1 chromosome 1, whole genome shotgun sequence', 60000),
          ('NC_900002.1', 'Testus fishii isolate T1 chromosome 2, whole genome shotgun sequence', 40000),
          ('NC_900003.1', 'Testus fishii isolate T1 chromosome 3, whole genome shotgun sequence', 25000),
          ('NW_900004.1', 'Testus fishii isolate T1 unplaced genomic scaffold S1, whole genome shotgun sequence', 8000)]
seqs = {cid: rand_seq(n) for cid, _, n in chroms}
MT_ID, MT_LEN = 'NC_999999.1', 16600
mt = rand_seq(MT_LEN)


def fasta(path, records):
    with open(path, 'w') as fh:
        for h, s in records:
            fh.write(f'>{h}\n' + '\n'.join(s[i:i + 70] for i in range(0, len(s), 70)) + '\n')


fasta(os.path.join(out, 'genome.fna'), [(f'{c} {d}', seqs[c]) for c, d, _ in chroms])
fasta(os.path.join(out, 'mito.fasta'), [(f'{MT_ID} Testus fishii mitochondrion, complete genome', mt)])

# mitogenome features (1-based, inclusive)
mt_feats = [('tRNA', '1..69', 'product', 'tRNA-Phe'), ('rRNA', '70..1020', 'product', '12S ribosomal RNA'),
            ('rRNA', '1092..2780', 'product', '16S ribosomal RNA'), ('CDS', '2850..3824', 'gene', 'ND1'),
            ('CDS', '5400..6950', 'gene', 'COX1'), ('CDS', 'complement(14000..14522)', 'gene', 'ND6'),
            ('CDS', '14600..15740', 'gene', 'CYTB'), ('D-loop', '15900..16600', None, None)]
with open(os.path.join(out, 'mito.gb'), 'w') as fh:
    fh.write(f'LOCUS       {MT_ID[:-2]}   {MT_LEN} bp    DNA     circular VRT 01-JAN-2026\n')
    fh.write(f'ACCESSION   {MT_ID[:-2]}\nVERSION     {MT_ID}\nFEATURES             Location/Qualifiers\n')
    fh.write(f'     source          1..{MT_LEN}\n                     /organism="Testus fishii"\n')
    for key, loc, q, v in mt_feats:
        fh.write(f'     {key:<16}{loc}\n')
        if q:
            fh.write(f'                     /{q}="{v}"\n')
    fh.write('ORIGIN\n//\n')

# nuclear annotation: an rRNA gene (the planted hotspot) and a protein-coding gene
with open(os.path.join(out, 'genomic.gff'), 'w') as fh:
    fh.write('##gff-version 3\n')
    fh.write('NC_900002.1\ttest\tgene\t10001\t12000\t.\t+\t.\tID=gene-rrn;Name=rrn28s;gene_biotype=rRNA\n')
    fh.write('NC_900001.1\ttest\tgene\t30001\t33000\t.\t-\t.\tID=gene-abc;Name=abc1;gene_biotype=protein_coding\n')

# reads: (source sequence, weight); fragments 60-400 bp, 150-bp reads, TruSeq read-through
ADAPT1, ADAPT2 = 'AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC', 'AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTA'
sources = [(seqs[c], n) for c, _, n in chroms] + [(mt, 25 * MT_LEN), (seqs['NC_900002.1'][10000:12000], 40 * 2000)]
total = sum(w for _, w in sources)
with gzip.open(os.path.join(out, 'toy_R1.fastq.gz'), 'wt') as f1, gzip.open(os.path.join(out, 'toy_R2.fastq.gz'), 'wt') as f2:
    for i in range(20000):
        x, acc = rng.uniform(0, total), 0
        for s, w in sources:
            acc += w
            if x <= acc:
                break
        L = min(len(s), rng.randint(60, 400))
        p = rng.randint(0, len(s) - L)
        frag = s[p:p + L]
        if rng.random() < 0.5:
            frag = rc(frag)
        r1 = (frag + ADAPT1 + rand_seq(150))[:150]
        r2 = (rc(frag) + ADAPT2 + rand_seq(150))[:150]
        for fh, r in ((f1, r1), (f2, r2)):
            fh.write(f'@toy{i}/{1 if fh is f1 else 2}\n{r}\n+\n{"I" * 150}\n')

with open(os.path.join(out, 'samples.tsv'), 'w') as fh:
    fh.write('sample\tr1\tr2\treference\tgenome\tmito_fasta\tmito_genbank\tgff\tadapters\n')
    fh.write('toy\ttoy_R1.fastq.gz\ttoy_R2.fastq.gz\ttestus\tgenome.fna\tmito.fasta\tmito.gb\tgenomic.gff\t-\n')
print('toy data written to', out)
