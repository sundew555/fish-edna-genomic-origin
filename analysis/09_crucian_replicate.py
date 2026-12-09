"""鲫两个独立水样文库对比：论文 JY（2026-04，深测）vs CA60（2026-01 的 60 Gb 文库，原标为鲤鱼，线粒体鉴定为鲫属）。
同一参考、同一 Bowtie2 流程、不去重。JY 用论文仓库里的窗口计数（全部比对），CA60 分 MAPQ 三档。"""
import os, sys
import numpy as np, pandas as pd
from scipy.stats import spearmanr, pearsonr
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from importlib import import_module
load = import_module('07_mapq_summary').load
D = os.path.expanduser(os.environ.get('DATA_ROOT', '~/work/edna_revision_2612'))
jy = pd.read_csv(os.path.join(HERE, '../paper/bin_counts/JY.bin_counts_1kb.tsv.gz'), sep='\t').rename(columns={'sequence': 'id', 'start': 's', 'reads': 'JY'})
ca, _ = load(D + '/bins_mapq/CA60_bt2', D + '/refs/JY/ref.fa.fai')
m = jy[['id', 's', 'type', 'JY']].merge(ca, on=['id', 's'], how='left').fillna(0)
nuc, mt = m[m.type == 'chromosome'], m[m.type == 'mito']
print('bins', len(m), 'JY nuclear reads %d mito %d; CA60 nuclear %d mito %d' % (nuc.JY.sum(), mt.JY.sum(), nuc['all'].sum(), mt['all'].sum()))
f = {k: nuc[k] / nuc[k].mean() for k in ('JY', 'all', 'q1', 'q30')}
L = []
for k in ('all', 'q1', 'q30'):
    L.append(f'\n== JY vs CA60[{k}]   mito/nuclear density: JY %.0f, CA60 %.0f' % (mt.JY.mean() / nuc.JY.mean(), mt[k].mean() / nuc[k].mean()))
    for w in (1, 10, 100, 1000):
        g = nuc.assign(w=nuc.s // (w * 1000)).groupby(['id', 'w'])[['JY', k]].sum()
        L.append(f' {w} kb windows: spearman %.3f, pearson(log) %.3f' % (spearmanr(g.JY, g[k])[0], pearsonr(np.log1p(g.JY), np.log1p(g[k]))[0]))
    for top in (30, 100, 1000):
        L.append(f' top{top} overlap %d' % len(set(f['JY'].nlargest(top).index) & set(f[k].nlargest(top).index)))
    a = set(nuc.index[nuc.JY > mt.JY.mean()]); b = set(nuc.index[nuc[k] > mt[k].mean()]); u = sorted(a | b)
    L.append(' bins above mito: JY %d, CA60 %d, shared %d' % (len(a), len(b), len(a & b)))
    h = sorted(set(nuc.index[f['JY'] >= 10]) | set(nuc.index[f[k] >= 10]))
    L.append(' bins >=10x mean in either (%d): fold pearson(log) %.3f, spearman %.3f' % (len(h), pearsonr(np.log(f['JY'][h] + .01), np.log(f[k][h] + .01))[0], spearmanr(f['JY'][h], f[k][h])[0]))
ch = nuc.groupby('id')[['JY', 'all']].sum()
L.append('\nchromosome totals JY vs CA60 pearson %.3f' % pearsonr(ch.JY, ch['all'])[0])
print('\n'.join(L))
t = nuc.assign(fold_JY=f['JY'], fold_CA60=f['all'], fold_CA60_q30=f['q30'])
# bins with at least ten times the mean nuclear bin in either library (Figure 6c)
t[(t.fold_JY >= 10) | (t.fold_CA60 >= 10)].to_csv(os.path.join(HERE, '../results/crucian_replicate_hot_bins.tsv'), sep='\t', index=False, float_format='%.4f')
pd.set_option('display.width', 200)
print(t.nlargest(12, 'fold_JY')[['id', 's', 'JY', 'all', 'q30', 'fold_JY', 'fold_CA60']].round(1).to_string())
print(t.nlargest(12, 'fold_CA60')[['id', 's', 'JY', 'all', 'q30', 'fold_JY', 'fold_CA60']].round(1).to_string())
