#!/usr/bin/env python3
"""Stage 4, part 1: reference-free clustering of repetitive reads (graph clustering in the manner of
RepeatExplorer2, which is not installed here; built from mmseqs2 and union-find).

1 sample N fish reads (primary alignments in the BAM of reads mapped to the fish reference, length >= MINLEN)
  with a fixed seed; two replicate samples (seeds 1 and 2)
2 all-against-all similarity search with mmseqs2 (nucleotide, both strands): identity >= 90 % over >= 55 % of
  both reads (the RepeatExplorer2 thresholds), at most MAXSEQS hits per read
3 graph: reads are nodes, hits are edges; clusters are the connected components (RepeatExplorer2 superclusters)
4 table of clusters with >= MINCL reads: size, share of the sampled reads, member read names written per cluster

Outputs in OUT_DIR/rep<seed>/: reads.fa, hits.m8, clusters.tsv, members.tsv.gz, DONE.
usage: stage4_cluster.py CODE BAM N OUT_DIR THREADS [SEEDS=1,2]
"""
import gzip
import os
import subprocess
import sys

import numpy as np
import pandas as pd

ENV = os.path.expanduser('~/miniconda3/envs')
SAMTOOLS = f'{ENV}/edna_remap/bin/samtools'
MMSEQS = f'{ENV}/comp/bin/mmseqs'
MINLEN, MAXSEQS, MINCL = 100, 300, 20


def sh(cmd, **kw):
    return subprocess.run(cmd, check=True, **kw)


def sample(bam, n, seed, out_fa):
    if os.path.exists(out_fa):
        return
    idx = sh([SAMTOOLS, 'idxstats', bam], capture_output=True, text=True).stdout
    total = sum(int(l.split('\t')[2]) for l in idx.splitlines())
    frac = min(0.999, 1.3 * n / total)                     # oversample, then keep the first n of length >= MINLEN
    p = subprocess.Popen([SAMTOOLS, 'view', '-F', '0x904', '--subsample', f'{frac:.6f}', '--subsample-seed', str(seed), bam],
                         stdout=subprocess.PIPE, text=True)
    k = 0
    with open(out_fa + '.tmp', 'w') as fh:
        for line in p.stdout:
            f = line.split('\t', 10)
            s = f[9]
            if len(s) < MINLEN:
                continue
            fh.write(f'>r{k}\n{s}\n')
            k += 1
            if k >= n:
                break
    p.kill()
    os.replace(out_fa + '.tmp', out_fa)
    print(f'sampled {k} reads (fraction {frac:.5f} of {total})', flush=True)


def find(par, x):
    while par[x] != x:
        par[x] = par[par[x]]
        x = par[x]
    return x


def main():
    code, bam, n, out, threads = sys.argv[1:6]
    seeds = [int(s) for s in (sys.argv[6] if len(sys.argv) > 6 else '1,2').split(',')]
    n = int(n)
    for seed in seeds:
        d = f'{out}/rep{seed}'
        os.makedirs(d, exist_ok=True)
        if os.path.exists(f'{d}/DONE'):
            print(code, seed, 'done'); continue
        fa = f'{d}/reads.fa'
        sample(bam, n, seed, fa)
        m8 = f'{d}/hits.m8'
        if not os.path.exists(m8):
            tmp = f'{d}/mm_tmp'
            sh([MMSEQS, 'easy-search', fa, fa, m8 + '.tmp', tmp, '--search-type', '3', '--min-seq-id', '0.9', '-c', '0.55',
                '--cov-mode', '0', '--max-seqs', str(MAXSEQS), '--threads', threads, '--format-output', 'query,target,pident,alnlen',
                '-v', '1'])
            os.replace(m8 + '.tmp', m8)
            sh(['rm', '-rf', tmp])
        nreads = sum(1 for l in open(fa) if l.startswith('>'))
        par = np.arange(nreads)
        with open(m8) as fh:
            for line in fh:
                q, t = line.split('\t', 2)[:2]
                a, b = int(q[1:]), int(t[1:])
                if a == b:
                    continue
                ra, rb = find(par, a), find(par, b)
                if ra != rb:
                    par[max(ra, rb)] = min(ra, rb)
        root = np.array([find(par, i) for i in range(nreads)])
        lab, size = np.unique(root, return_counts=True)
        order = np.argsort(-size)
        keep = order[size[order] >= MINCL]
        cid = {lab[j]: i + 1 for i, j in enumerate(keep)}
        cl = pd.DataFrame({'cluster': [f'CL{i + 1}' for i in range(len(keep))], 'reads': size[keep]})
        cl['share'] = cl.reads / nreads
        cl.insert(0, 'sample', code); cl.insert(1, 'seed', seed)
        cl.to_csv(f'{d}/clusters.tsv', sep='\t', index=False)
        with gzip.open(f'{d}/members.tsv.gz', 'wt') as fh:
            fh.write('read\tcluster\n')
            for i, r in enumerate(root):
                if r in cid:
                    fh.write(f'r{i}\tCL{cid[r]}\n')
        open(f'{d}/DONE', 'w').close()
        print(code, seed, f'{nreads} reads, {len(cl)} clusters >= {MINCL} reads, '
              f'{cl.share.sum():.3f} of reads in them; top 5:', cl.head(5)[['cluster', 'reads', 'share']].to_dict('records'), flush=True)


if __name__ == '__main__':
    main()
