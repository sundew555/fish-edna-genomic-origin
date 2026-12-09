#!/usr/bin/env python3
"""Genome-wide summary of where the eDNA reads of one sample come from.

Inputs are the outputs of the other steps; only --sample, --ref, --bins and --outdir are required.

Writes to OUTDIR:
  SAMPLE.summary.tsv        metric / value (mapping, bin distribution, densities, correlations)
  SAMPLE.per_sequence.tsv   per chromosome / scaffold / mitogenome: length, reads, reads per Mb
  SAMPLE.top_bins.tsv       the N bins with most reads (label <chromosome>_bin<k>, 1-based k)
  SAMPLE.hotspots.tsv       nuclear bins with more than --hotspot reads
  SAMPLE.read_classes.tsv   nuclear bins per read-count class
  SAMPLE.bin_frequency.tsv  number of nuclear bins with each read count (for frequency plots)
With --gff, top bins and hotspots list the overlapping annotated genes and their biotypes
(e.g. rRNA arrays), which is usually the first clue to what a nuclear eDNA hotspot is.

usage: summarize.py --sample S --ref REF_DIR --bins S.bin_counts.tsv --outdir DIR
                    [--flagstat F] [--trimlog F] [--bowtie2-log F] [--mito-genes F] [--gff F]
                    [--top 30] [--top-exclude-unplaced] [--hotspot 1000] [--classes 50,100,500,1000]
"""
import argparse
import gzip
import os
import re

import numpy as np
import pandas as pd
from scipy import stats


def read_flagstat(path):
    t = open(path).read()
    g = lambda pat: int(re.search(pat, t).group(1))
    total, mapped = g(r'(\d+) \+ \d+ in total'), g(r'(\d+) \+ \d+ mapped \(')
    paired, proper = g(r'(\d+) \+ \d+ paired in sequencing'), g(r'(\d+) \+ \d+ properly paired')
    return {'reads_total': total, 'reads_mapped': mapped, 'mapped_pct': 100 * mapped / total,
            'properly_paired_pct': 100 * proper / paired if paired else np.nan}


def read_trimlog(path):
    m = re.search(r'Input Read Pairs: (\d+) Both Surviving: (\d+) \(([\d.]+)%\) Forward Only Surviving: (\d+) '
                  r'\(([\d.]+)%\) Reverse Only Surviving: (\d+) \(([\d.]+)%\) Dropped: (\d+)', open(path).read())
    if not m:
        return {}
    g = m.groups()
    return {'input_read_pairs': int(g[0]), 'both_surviving_pct': float(g[2]),
            'forward_only': int(g[3]), 'reverse_only': int(g[5]), 'dropped_pairs': int(g[7])}


def read_gff_genes(path):
    """gene / pseudogene records of a GFF3 (NCBI style): seqid, start (0-based), end, name, biotype."""
    op = gzip.open if path.endswith('.gz') else open
    rows = []
    with op(path, 'rt') as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            p = line.rstrip('\n').split('\t')
            if len(p) < 9 or p[2] not in ('gene', 'pseudogene'):
                continue
            at = dict(kv.split('=', 1) for kv in p[8].split(';') if '=' in kv)
            name = at.get('Name') or at.get('gene') or at.get('ID', '')
            rows.append((p[0], int(p[3]) - 1, int(p[4]), name, at.get('gene_biotype', at.get('biotype', p[2]))))
    return pd.DataFrame(rows, columns=['seqid', 'start', 'end', 'name', 'biotype'])


def annotate(bins, genes):
    """Overlapping genes for a (small) table of bins."""
    names, types = [], []
    by_seq = dict(tuple(genes.groupby('seqid'))) if genes is not None else {}
    for sid, s, e in zip(bins.id, bins.start, bins.end):
        g = by_seq.get(sid)
        hit = g[(g.start < e) & (g.end > s)] if g is not None else []
        names.append(','.join(hit.name) if len(hit) else '')
        types.append(','.join(sorted(set(hit.biotype))) if len(hit) else '')
    out = bins.copy()
    out['genes'], out['gene_biotypes'] = names, types
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--sample', required=True)
    ap.add_argument('--ref', required=True)
    ap.add_argument('--bins', required=True)
    ap.add_argument('--outdir', required=True)
    ap.add_argument('--flagstat'); ap.add_argument('--trimlog'); ap.add_argument('--bowtie2-log')
    ap.add_argument('--mito-genes'); ap.add_argument('--gff')
    ap.add_argument('--top', type=int, default=30)
    ap.add_argument('--top-exclude-unplaced', action='store_true')
    ap.add_argument('--hotspot', type=int, default=1000)
    ap.add_argument('--classes', default='50,100,500,1000')
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    S, out = a.sample, lambda name: os.path.join(a.outdir, f'{a.sample}.{name}.tsv')

    info = pd.read_csv(os.path.join(a.ref, 'seq_info.tsv'), sep='\t', dtype={'label': str}).set_index('id')
    bin_size = int(open(os.path.join(a.ref, 'bin_size.txt')).read()) if os.path.exists(os.path.join(a.ref, 'bin_size.txt')) else 1000
    d = pd.read_csv(a.bins, sep='\t', header=None, names=['id', 'start', 'end', 'reads'])
    d['type'] = d.id.map(info.type)
    d['label'] = d.id.map(info.label) + '_bin' + (d.start // bin_size + 1).astype(str)
    genes = read_gff_genes(a.gff) if a.gff else None

    r = {'sample': S, 'bin_size': bin_size}
    if a.trimlog and os.path.exists(a.trimlog):
        r.update(read_trimlog(a.trimlog))
    if a.flagstat and os.path.exists(a.flagstat):
        r.update(read_flagstat(a.flagstat))
    if a.bowtie2_log and os.path.exists(a.bowtie2_log):
        m = re.search(r'([\d.]+)% overall alignment rate', open(a.bowtie2_log).read())
        r['bowtie2_overall_alignment_pct'] = float(m.group(1)) if m else np.nan

    # ---- per sequence
    g = d.groupby('id', sort=False).agg(length=('end', 'max'), reads=('reads', 'sum'), bins=('reads', 'size'),
                                        max_bin_reads=('reads', 'max'))
    g.insert(0, 'label', info.label.reindex(g.index)); g.insert(1, 'type', info.type.reindex(g.index))
    g['reads_per_Mb'] = g.reads / g.length * 1e6
    g.to_csv(out('per_sequence'), sep='\t', float_format='%.2f')
    chrom, mt = g[g.type == 'chromosome'], g[g.type == 'mito']
    r.update({'n_chromosomes': len(chrom), 'n_unplaced': int((g.type == 'unplaced').sum()), 'n_mitogenome': len(mt),
              'n_bins': len(d), 'read_bin_overlaps_total': int(d.reads.sum())})

    # ---- nuclear bins
    nuc = d[d.type != 'mito']
    r['n_nuclear_bins'] = len(nuc)
    r['nuclear_bins_zero_reads_pct'] = 100 * (nuc.reads == 0).mean()
    r['nuclear_bins_lt100_pct'] = 100 * (nuc.reads < 100).mean()
    r[f'nuclear_bins_gt{a.hotspot}_n'] = int((nuc.reads > a.hotspot).sum())
    r['nuclear_bin_reads_median'] = float(nuc.reads.median())
    r['nuclear_bin_reads_mean'] = float(nuc.reads.mean())
    i = nuc.reads.idxmax()
    r['nuclear_bin_max_reads'] = int(nuc.reads[i]); r['nuclear_bin_max_label'] = nuc.label[i]
    edges = [0] + [int(x) for x in a.classes.split(',')]
    cls = []
    for lo, hi in zip(edges, edges[1:] + [None]):
        sel = (nuc.reads >= lo) & (nuc.reads < hi) if hi else (nuc.reads >= lo)
        cls.append((f'{lo}-{hi}' if hi else f'>={lo}', int(sel.sum()), 100 * sel.mean()))
    pd.DataFrame(cls, columns=['reads_per_bin', 'nuclear_bins', 'pct']).to_csv(out('read_classes'), sep='\t', index=False,
                                                                              float_format='%.4f')
    nuc.reads.value_counts().sort_index().rename_axis('reads_per_bin').rename('nuclear_bins').to_csv(out('bin_frequency'), sep='\t')

    # ---- densities and correlations
    if len(chrom):
        r['chromosome_reads_per_Mb_min'] = chrom.reads_per_Mb.min()
        r['chromosome_reads_per_Mb_median'] = chrom.reads_per_Mb.median()
        r['chromosome_reads_per_Mb_max'] = chrom.reads_per_Mb.max()
    if len(mt):
        r['mito_reads'] = int(mt.reads.iloc[0]); r['mito_reads_per_Mb'] = mt.reads_per_Mb.iloc[0]
        if len(chrom):
            r['mito_vs_chromosome_density_min_fold'] = r['mito_reads_per_Mb'] / r['chromosome_reads_per_Mb_max']
            r['mito_vs_chromosome_density_max_fold'] = r['mito_reads_per_Mb'] / r['chromosome_reads_per_Mb_min']
    if len(chrom) >= 3:
        pr, sr = stats.pearsonr(chrom.length, chrom.reads), stats.spearmanr(chrom.length, chrom.reads)
        r.update({'length_vs_reads_pearson_r': pr[0], 'length_vs_reads_pearson_p': pr[1],
                  'length_vs_reads_spearman_rho': sr[0], 'length_vs_reads_spearman_p': sr[1]})

    # ---- top bins and hotspots (ties keep genome order)
    pool = d[d.type != 'unplaced'] if a.top_exclude_unplaced else d
    top = pool.sort_values('reads', ascending=False, kind='stable').head(a.top)
    top = annotate(top[['label', 'id', 'start', 'end', 'type', 'reads']], genes)
    top.insert(0, 'rank', range(1, len(top) + 1))
    top.to_csv(out('top_bins'), sep='\t', index=False)
    r[f'top{a.top}_bins_mito_n'] = int((top.type == 'mito').sum())
    hot = nuc[nuc.reads > a.hotspot].sort_values('reads', ascending=False, kind='stable')
    annotate(hot[['label', 'id', 'start', 'end', 'type', 'reads']], genes).to_csv(out('hotspots'), sep='\t', index=False)
    if genes is not None and len(hot):
        bt = annotate(hot[['label', 'id', 'start', 'end', 'type', 'reads']], genes).gene_biotypes
        r['hotspots_overlapping_rRNA_genes_n'] = int(bt.str.contains('rRNA').sum())

    # ---- mitochondrial genes
    if a.mito_genes and os.path.exists(a.mito_genes):
        mg = pd.read_csv(a.mito_genes, sep='\t')
        r['mito_genes_top5'] = ', '.join(mg.sort_values('reads', ascending=False).gene.head(5))

    pd.Series(r).to_csv(out('summary'), sep='\t', header=['value'], index_label='metric', float_format='%.6g')
    print(f'{S}: {len(d)} bins, top bin {top.label.iloc[0]} ({top.reads.iloc[0]} reads), '
          f'{r["nuclear_bins_lt100_pct"]:.2f}% of nuclear bins < 100 reads -> {a.outdir}')


if __name__ == '__main__':
    main()
