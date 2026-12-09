#!/usr/bin/env python3
"""Stage 4, part 1b: split the connected components ("superclusters") into clusters by Louvain community
detection (multilevel modularity, as RepeatExplorer2 does), because a few bridging reads join unrelated
families into one component.

The whole read graph is built from hits.m8 (edge weight = identity x alignment length / 100), communities are
found once over it, and every community with >= MINCL reads is a cluster; each cluster keeps the
supercluster it lies in. Run with the venv that has python-igraph.

Outputs in each replicate directory: clusters_louvain.tsv, members_louvain.tsv.gz, LOUVAIN.DONE
usage: stage4_louvain.py REP_DIR [REP_DIR ...]
"""
import gzip
import os
import random
import sys

import igraph as ig
import numpy as np
import pandas as pd

MINCL, SEED = 20, 1


def main():
    for d in sys.argv[1:]:
        if os.path.exists(f'{d}/LOUVAIN.DONE'):
            print(d, 'done'); continue
        n = sum(1 for line in open(f'{d}/reads.fa') if line.startswith('>'))
        src, dst, w = [], [], []
        with open(f'{d}/hits.m8') as fh:
            for line in fh:
                q, t, pid, al = line.split('\t')
                a, b = int(q[1:]), int(t[1:])
                if a < b:                                  # one edge per pair; self hits dropped
                    src.append(a); dst.append(b); w.append(float(pid) * int(al) / 100)
        g = ig.Graph(n=n, edges=list(zip(src, dst)), directed=False)
        g.es['weight'] = w
        g = g.simplify(combine_edges='max')
        random.seed(SEED)
        comm = g.community_multilevel(weights='weight')
        memb = np.array(comm.membership)
        comp = np.array(g.connected_components().membership)
        lab, size = np.unique(memb, return_counts=True)
        order = np.argsort(-size)
        keep = order[size[order] >= MINCL]
        cid = {lab[j]: f'CL{i + 1}' for i, j in enumerate(keep)}
        csize = pd.Series(comp).value_counts()
        sc_rank = {c: f'SC{i + 1}' for i, c in enumerate(csize.index)}
        rows = []
        for j in keep:
            idx = np.flatnonzero(memb == lab[j])
            sc = pd.Series(comp[idx]).value_counts().index[0]
            rows.append((cid[lab[j]], len(idx), len(idx) / n, sc_rank[sc], int(csize[sc])))
        cl = pd.DataFrame(rows, columns=['cluster', 'reads', 'share', 'supercluster', 'supercluster_reads'])
        cl.to_csv(f'{d}/clusters_louvain.tsv.tmp', sep='\t', index=False)
        with gzip.open(f'{d}/members_louvain.tsv.gz', 'wt') as fh:
            fh.write('read\tcluster\n')
            for i, m in enumerate(memb):
                if m in cid:
                    fh.write(f'r{i}\t{cid[m]}\n')
        os.replace(f'{d}/clusters_louvain.tsv.tmp', f'{d}/clusters_louvain.tsv')
        open(f'{d}/LOUVAIN.DONE', 'w').close()
        print(d, f'{g.ecount()} edges, modularity {comm.modularity:.3f}, {len(cl)} clusters >= {MINCL} reads '
              f'({cl.share.sum():.3f} of reads); top 8:', flush=True)
        print(cl.head(8).round(4).to_string(index=False), flush=True)


if __name__ == '__main__':
    main()
