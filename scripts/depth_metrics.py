#!/usr/bin/env python3
"""How do the read-density results depend on sequencing depth?

Each sample's mapped reads (from bam_to_reads.py) are down-sampled to a series of depths, given
as numbers of clean reads (paired and unpaired reads counted individually, as in the paper).
A read pair is kept when the hash of its name, salted with the replicate number, falls below
the sampling fraction; down-samples of one replicate are therefore nested.  Down-sampling the
mapped reads is equivalent to down-sampling the clean reads before mapping, because Bowtie2
maps every pair independently.

At every depth the metrics of the paper are recomputed (see METRICS) and compared with the
full-depth result of the same sample.

Mitochondrial gene counts are taken from the mitogenome-only alignment when its table is given
(bam_to_reads.py on SAMPLE.mito.bam), as in the paper; otherwise from the whole-genome alignment.

usage: depth_metrics.py -o OUT_DIR [--reps 5] [--depths 1e6,2e6,...] SAMPLE_SPEC ...
  SAMPLE_SPEC = name:reads.npz:REF_DIR:clean_reads:mito.gb[:mito_reads.npz]
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
DEPTHS = [1e6, 2e6, 5e6, 1e7, 2e7, 4.4e7, 1e8, 2e8, 4e8]
METRICS = {
    'mapped_reads': 'alignments (mapped reads)',
    'nuclear_breadth': 'fraction of nuclear-chromosome bins with >= 1 read',
    'pct_bins_lt100': '% of chromosome + mitogenome bins with < 100 reads',
    'pct_bins_gt1000': '% of chromosome + mitogenome bins with > 1000 reads',
    'r_length': 'Pearson r, chromosome length vs reads (assembled chromosomes)',
    'mito_fold': 'mitogenome reads per Mb / nuclear-chromosome reads per Mb',
    'top30_shared': 'bins shared with the full-depth top 30 (chromosomes + mitogenome)',
    'top30_mito': 'mitochondrial bins in the top 30',
    'rho_bins': 'Spearman rho of nuclear-chromosome bin counts with full depth',
    'hot_n': 'nuclear hotspots (>= 50x the mean nuclear bin count, >= 10 reads)',
    'hot_recall': 'fraction of full-depth hotspots found',
    'hot_precision': 'fraction of hotspots that are full-depth hotspots',
    'rho_mito_genes': 'Spearman rho of mitochondrial gene counts with full depth',
}


def load_mito_features(gb):
    sys.path.insert(0, HERE)
    try:
        from mito_genes import parse_genbank, gene_name, KEEP
    finally:
        sys.path.pop(0)
    import re
    _, feats = parse_genbank(gb)
    out = []
    for key, segs, _strand, q in feats:
        if key not in KEEP:
            continue
        if key == 'misc_feature' and not re.search(r'control region|d-loop', ' '.join(q.values()), re.I):
            continue
        out.append((gene_name(key, q), segs))
    return out


def salted(h, rep):
    """uniform [0, 1) per read pair; rep 0 uses the plain hash"""
    x = h if rep == 0 else (h ^ np.uint64(0x9E3779B97F4A7C15 * rep % 2**64)) * np.uint64(0xBF58476D1CE4E5B9)
    x = x ^ (x >> np.uint64(31))
    return (x >> np.uint64(11)).astype(np.float64) / 2.0**53


class Sample:
    def __init__(self, spec):
        self.name, npz, self.ref, total, gb, *mito_npz = spec.split(':')
        self.total = float(total)
        d = np.load(npz)
        self.lo, self.hi, self.h, self.nbins = d['lo'], d['hi'], d['h'], int(d['nbins'])
        m = np.load(mito_npz[0]) if mito_npz else d
        self.ms, self.me, self.mh = m['mt_start'], m['mt_end'], m['mt_h']
        bins = pd.read_csv(f'{self.ref}/bins.bed', sep='\t', header=None, names=['id', 'start', 'end'])
        info = pd.read_csv(f'{self.ref}/seq_info.tsv', sep='\t')
        bins = bins.merge(info[['id', 'label', 'type']], on='id', how='left')
        self.type = bins.type.to_numpy()
        self.seq = bins.id.to_numpy()
        self.chrom = self.type == 'chromosome'
        self.mito = self.type == 'mito'
        self.keep = self.chrom | self.mito                      # basis of Figure 3: no unplaced
        self.chrom_len = info[info.type == 'chromosome'].set_index('id').length
        self.mt_len = float(info[info.type == 'mito'].length.iloc[0])
        self.nuc_len = float(self.chrom_len.sum())
        self.feats = load_mito_features(gb)
        self.full = self.counts(np.ones(len(self.h), bool))
        self.full_genes = self.gene_counts(np.ones(len(self.mh), bool))
        self.full_top = set(self.top30(self.full))
        self.full_hot = self.hotspots(self.full)

    def counts(self, keep):
        lo, hi = self.lo[keep], self.hi[keep]
        return np.bincount(lo, minlength=self.nbins) + np.bincount(hi[hi > lo], minlength=self.nbins)

    def gene_counts(self, keep):
        s, e = self.ms[keep], self.me[keep]                     # 0-based half-open
        return np.array([sum(int(((s < b) & (e > a - 1)).sum()) for a, b in segs) for _, segs in self.feats])

    def top30(self, c):
        idx = np.flatnonzero(self.keep)
        return idx[np.argsort(-c[idx], kind='stable')[:30]]

    def hotspots(self, c):
        nuc = c[self.chrom]
        thr = max(50 * nuc.mean(), 10)
        return set(np.flatnonzero(self.chrom & (c >= thr)))

    def metrics(self, c, genes):
        nuc = c[self.chrom]
        per_chrom = pd.Series(c[self.chrom]).groupby(self.seq[self.chrom]).sum()
        per_chrom = per_chrom.reindex(self.chrom_len.index)
        both = c[self.keep]
        top = self.top30(c)
        hot = self.hotspots(c)
        mito_density = c[self.mito].sum() / self.mt_len
        nuc_density = nuc.sum() / self.nuc_len
        rho = stats.spearmanr(nuc, self.full[self.chrom]).statistic if nuc.any() else np.nan
        return {
            'nuclear_breadth': float((nuc > 0).mean()),
            'pct_bins_lt100': 100 * float((both < 100).mean()),
            'pct_bins_gt1000': 100 * float((both > 1000).mean()),
            'r_length': stats.pearsonr(self.chrom_len.values, per_chrom.values).statistic,
            'mito_fold': mito_density / nuc_density if nuc_density else np.nan,
            'top30_shared': len(set(top) & self.full_top),
            'top30_mito': int(self.mito[top].sum()),
            'rho_bins': rho,
            'hot_n': len(hot),
            'hot_recall': len(hot & self.full_hot) / len(self.full_hot) if self.full_hot else np.nan,
            'hot_precision': len(hot & self.full_hot) / len(hot) if hot else np.nan,
            'rho_mito_genes': stats.spearmanr(genes, self.full_genes).statistic if genes.any() else np.nan,
        }


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('samples', nargs='+')
    ap.add_argument('-o', '--outdir', required=True)
    ap.add_argument('--reps', type=int, default=5)
    ap.add_argument('--depths', default=','.join(f'{d:g}' for d in DEPTHS))
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    depths = [float(x) for x in a.depths.split(',')]

    rows, genes_rows = [], []
    for spec in a.samples:
        s = Sample(spec)
        print(f'{s.name}: {len(s.h):,} alignments, {s.total:,.0f} clean reads, '
              f'{len(s.full_hot)} full-depth hotspots', flush=True)
        plan = [(d, r) for d in depths if d < s.total for r in range(a.reps)] + [(s.total, 0)]
        for depth, rep in plan:
            f = depth / s.total
            u, um = salted(s.h, rep), salted(s.mh, rep)
            keep, mkeep = u < f, um < f
            c, g = s.counts(keep), s.gene_counts(mkeep)
            m = {'sample': s.name, 'clean_reads': depth, 'fraction': f, 'rep': rep,
                 'full_depth': depth == s.total, 'mapped_reads': int(keep.sum())}
            m.update(s.metrics(c, g))
            rows.append(m)
            if rep == 0:
                genes_rows += [{'sample': s.name, 'clean_reads': depth, 'gene': n, 'reads': int(x)}
                               for (n, _), x in zip(s.feats, g)]
    out = pd.DataFrame(rows)
    out.to_csv(f'{a.outdir}/depth_metrics_all.tsv', sep='\t', index=False)
    summ = out.groupby(['sample', 'clean_reads']).agg(['mean', 'std']).drop(columns=['rep', 'full_depth'], level=0)
    summ.columns = [f'{m}_{s}' for m, s in summ.columns]
    summ.reset_index().to_csv(f'{a.outdir}/depth_metrics_summary.tsv', sep='\t', index=False)
    pd.DataFrame(genes_rows).to_csv(f'{a.outdir}/depth_mito_genes.tsv', sep='\t', index=False)
    with open(f'{a.outdir}/README_metrics.txt', 'w') as fh:
        fh.write('\n'.join(f'{k}\t{v}' for k, v in METRICS.items()) + '\n')
    print('->', a.outdir)


if __name__ == '__main__':
    main()
