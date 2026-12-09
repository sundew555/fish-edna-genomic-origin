#!/usr/bin/env python3
"""Stage 4, part 2: annotate the read clusters and compare them with stage 3.

For each replicate sample: the sampled reads are aligned (bowtie2, end to end) to the stage 3 feature library
of the species; each cluster takes the family (library sequence) carrying most of its aligned reads, and the
class of that family, when at least half of its reads align to the library (otherwise 'unannotated').
Cluster-based share of a family or class = reads of the clusters assigned to it / all sampled reads.

Outputs in STAGE4_DIR/<code>/: rep<seed>/cluster_annotation.tsv, family_shares.tsv (both replicates and the
stage 3 shares), class_shares.tsv, replicate_check.tsv.
Stage 3 share of a family = its reads on the library / reads of the same chunks aligned to the fish reference
(FISH_READS: count of mapped reads of the chunks used in stage 3).
usage: stage4_annotate.py CODE STAGE4_DIR STAGE3_DIR FISH_READS THREADS
"""
import gzip
import os
import subprocess
import sys

import numpy as np
import pandas as pd

ENV = os.path.expanduser('~/miniconda3/envs')
SAMTOOLS = f'{ENV}/edna_remap/bin/samtools'
BOWTIE2 = f'{ENV}/edna_remap/bin/bowtie2'
RM = f'{ENV}/repeatmasker/bin/RepeatMasker'
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stage2_annotation import rm_class  # noqa: E402


def main():
    code, s4, s3, fish, threads = sys.argv[1:6]
    fish = float(fish)
    d4, d3 = f'{s4}/{code}', f'{s3}/{code}'
    meta = pd.read_csv(f'{d3}/library.tsv', sep='\t').set_index('ref')
    fam_tab, cls_tab = {}, {}
    for rep in sorted(x for x in os.listdir(d4) if x.startswith('rep')):
        d = f'{d4}/{rep}'
        aln = f'{d}/reads_vs_library.tsv'
        if not os.path.exists(aln):
            cmd = (f'{BOWTIE2} -p {threads} -f -x {d3}/library -U {d}/reads.fa --no-unal 2> {d}/bowtie2.log '
                   f'| {SAMTOOLS} view -F 0x904 - | cut -f1,3 > {aln}.tmp')
            subprocess.run(cmd, shell=True, check=True)
            os.replace(aln + '.tmp', aln)
        hit = pd.read_csv(aln, sep='\t', header=None, names=['read', 'ref'])
        nreads = sum(1 for line in open(f'{d}/reads.fa') if line.startswith('>'))
        mem = pd.read_csv(f'{d}/members_louvain.tsv.gz', sep='\t')          # Louvain clusters (stage4_louvain.py)
        mem = mem.merge(hit, on='read', how='left')
        mem['ref'] = mem.ref.where(~mem.ref.fillna('').str.startswith('base|'), np.nan)   # baseline is not a family
        cl = pd.read_csv(f'{d}/clusters_louvain.tsv', sep='\t').set_index('cluster')
        rows = []
        for c, g in mem.groupby('cluster'):
            a = g.ref.dropna()
            frac = len(a) / len(g)
            top = a.value_counts().index[0] if len(a) else ''
            topshare = float(a.value_counts().iloc[0] / len(a)) if len(a) else 0.0
            cls = meta.loc[top, 'class'] if (top and frac >= 0.5) else 'unannotated'
            rows.append((c, len(g), len(g) / nreads, frac, top if frac >= 0.5 else '', topshare, cls))
        ca = pd.DataFrame(rows, columns=['cluster', 'reads', 'share', 'aligned_to_library', 'family', 'family_share_of_aligned', 'class'])
        ca['supercluster'] = cl.supercluster.reindex(ca.cluster).to_numpy()
        # RepeatMasker class of each cluster: up to 50 reads per cluster, species library + Dfam (stage 3 mask_lib.fa)
        rmd = f'{d}/rm'
        os.makedirs(rmd, exist_ok=True)
        sub = f'{rmd}/cluster_reads.fa'
        if not os.path.exists(f'{sub}.out'):
            pick = mem.sample(frac=1, random_state=1).groupby('cluster').head(50)
            want = dict(zip(pick.read, pick.cluster))
            with open(sub, 'w') as fh:
                name = None
                for line in open(f'{d}/reads.fa'):
                    if line.startswith('>'):
                        name = line[1:].strip()
                    elif name in want:
                        fh.write(f'>{name}|{want[name]}\n{line}')
            subprocess.run([RM, '-lib', f'{d3}/mask_lib.fa', '-pa', str(max(1, int(threads) // 4)), '-no_is', '-dir', rmd, sub],
                           check=True, capture_output=True, env={**os.environ, 'PATH': os.path.dirname(RM) + os.pathsep + os.environ['PATH']})
        votes = {}
        if os.path.exists(f'{sub}.out'):
            for line in open(f'{sub}.out'):
                x = line.split()
                if len(x) < 11 or not x[0].isdigit():
                    continue
                c = rm_class(x[9], x[10])
                if c and c != 'simple':
                    votes.setdefault(x[4].split('|')[1], {}).setdefault(x[4], c)   # one vote per read
        rmc = {k: pd.Series(list(v.values())).value_counts() for k, v in votes.items()}
        nsub = mem.groupby('cluster').size().clip(upper=50)
        ca['rm_class'] = [rmc[c].index[0] if c in rmc and rmc[c].iloc[0] >= 0.3 * nsub[c] else 'none' for c in ca.cluster]
        ca['rm_class_reads'] = [int(rmc[c].iloc[0]) if c in rmc else 0 for c in ca.cluster]
        ca['class_final'] = np.where(ca['class'] != 'unannotated', ca['class'], ca.rm_class)
        ca = ca.sort_values('reads', ascending=False)
        ca.to_csv(f'{d}/cluster_annotation.tsv', sep='\t', index=False)
        fam_tab[rep] = ca[ca.family != ''].groupby('family').reads.sum() / nreads
        cls_tab[rep] = ca.groupby('class_final').reads.sum() / nreads
        print(code, rep, f'{len(ca)} clusters, {ca.share.sum():.3f} of reads in clusters; top 10:')
        print(ca.head(10).round(4).to_string(index=False))
    fd = pd.read_csv(f'{d3}/family_depth.tsv', sep='\t').set_index('ref')
    st3 = fd.reads / fish
    fam = pd.DataFrame(fam_tab).fillna(0)
    fam['stage3'] = st3.reindex(fam.index).fillna(0)
    fam['class'] = meta['class'].reindex(fam.index)
    fam.insert(0, 'sample', code)
    fam.round(6).reset_index().rename(columns={'index': 'family'}).to_csv(f'{d4}/family_shares.tsv', sep='\t', index=False)
    cls = pd.DataFrame(cls_tab).fillna(0)
    s3c = st3[~fd['class'].isin(['baseline'])].groupby(fd['class']).sum()
    cls['stage3'] = s3c.reindex(cls.index).fillna(0)
    cls.insert(0, 'sample', code)
    cls.round(6).reset_index().rename(columns={'index': 'class'}).to_csv(f'{d4}/class_shares.tsv', sep='\t', index=False)
    reps = [c for c in fam.columns if c.startswith('rep')]
    chk = {'sample': code}
    if len(reps) == 2:
        x = fam[(fam[reps].max(axis=1) >= 1e-4)]
        chk['families_compared'] = len(x)
        chk['r_rep1_rep2'] = float(np.corrcoef(x[reps[0]], x[reps[1]])[0, 1])
        chk['r_log_rep1_rep2'] = float(np.corrcoef(np.log10(x[reps[0]] + 1e-6), np.log10(x[reps[1]] + 1e-6))[0, 1])
    m = (fam[reps].mean(axis=1) >= 1e-3) & (fam.stage3 > 0)
    ratio = fam[reps].mean(axis=1)[m] / fam.stage3[m]
    chk['major_families'] = int(m.sum())
    chk['within_2fold_of_stage3'] = int(((ratio >= 0.5) & (ratio <= 2)).sum())
    pd.DataFrame([chk]).round(4).to_csv(f'{d4}/replicate_check.tsv', sep='\t', index=False)
    print(pd.DataFrame([chk]).round(3).T.to_string(header=False))
    print(cls.round(4).to_string())


if __name__ == '__main__':
    main()
