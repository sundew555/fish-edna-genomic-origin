"""斑马鱼水样 eDNA 与皮肤组织 WGS 对比（同一参考 GRCz12、同一 Bowtie2 流程、不去重）。
皮肤组织是"纯基因组 DNA"基线：若水样的高密度窗口在组织里同样高，说明热点反映的是基因组拷贝数，
而不是水中差异保存；线粒体/核密度之比在水样与组织间的差别则给出线粒体在水中的相对富集。"""
import os, sys
import numpy as np, pandas as pd
from scipy.stats import spearmanr, pearsonr
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from importlib import import_module
load = import_module('07_mapq_summary').load
D = os.path.expanduser(os.environ.get('DATA_ROOT', '~/work/edna_revision_2612')) + '/mac_post/bins'
MT = 'NC_002333.2'
w, f = load(D + '/ZF_Water', D + '/ZF.fai'); s, _ = load(D + '/ZF_Skin', D + '/ZF.fai')
m = w.merge(s, on=['id', 's'], suffixes=('_W', '_S')); nuc, mt = m[m.id != MT], m[m.id == MT]
mtlen = 16596; L = []
for lab in ('Water', 'Skin'):
    fs = open(f'{D}/ZF_{lab}.flagstat').read().split('\n'); tot = int(fs[0].split()[0]); mp = int(fs[6].split()[0])
    L.append(f'{lab}: reads {tot}, mapped {mp} ({100 * mp / tot:.2f}%)')
for k in ('all', 'q1', 'q30'):
    W, S = nuc[k + '_W'], nuc[k + '_S']; mW = mt[k + '_W'].sum() / mtlen * 1000; mS = mt[k + '_S'].sum() / mtlen * 1000
    fW, fS = W / W.mean(), S / S.mean()
    L.append(f'\n== [{k}] nuclear reads water {W.sum():.0f} skin {S.sum():.0f}; mito reads water {mt[k + "_W"].sum():.0f} skin {mt[k + "_S"].sum():.0f}')
    L.append(f' mito/nuclear density: water {mW / W.mean():.0f}, skin {mS / S.mean():.0f}; water/skin = {(mW / W.mean()) / (mS / S.mean()):.2f}')
    a = set(nuc.index[W > mW]); b = set(nuc.index[S > mS])
    L.append(f' bins above mito: water {len(a)}, skin {len(b)}, shared {len(a & b)}')
    for w_ in (1, 10, 100, 1000):
        g = nuc.assign(w=nuc.s // (w_ * 1000)).groupby(['id', 'w'])[[k + '_W', k + '_S']].sum()
        L.append(f' {w_} kb windows: spearman %.3f, pearson(log) %.3f' % (spearmanr(g.iloc[:, 0], g.iloc[:, 1])[0], pearsonr(np.log1p(g.iloc[:, 0]), np.log1p(g.iloc[:, 1]))[0]))
    for top in (30, 100, 1000):
        L.append(f' top{top} overlap %d' % len(set(fW.nlargest(top).index) & set(fS.nlargest(top).index)))
    for thr in (10, 100):
        h = nuc.index[(fW >= thr) | (fS >= thr)]
        if len(h) < 3: L.append(f" bins >={thr}x mean in either: {len(h)}"); continue
        r = np.log2((fW[h] + .01) / (fS[h] + .01))
        L.append(f' bins >={thr}x mean in either ({len(h)}): fold pearson(log) %.3f; log2(water/skin) median %.2f, IQR %.2f..%.2f; within 2-fold %.0f%%' % (
            pearsonr(np.log(fW[h] + .01), np.log(fS[h] + .01))[0], r.median(), r.quantile(.25), r.quantile(.75), 100 * (r.abs() <= 1).mean()))
    ok = (W >= 20) & (S >= 20); r = np.log2(fW[ok] / fS[ok])
    L.append(f' all bins with >=20 reads in both ({ok.sum()}): log2(water/skin) sd %.3f, 1%%..99%% %.2f..%.2f' % (r.std(), r.quantile(.01), r.quantile(.99)))
    L.append(f' share of nuclear reads in top 0.1%% bins: water %.2f%%, skin %.2f%%' % (100 * W.nlargest(len(W) // 1000).sum() / W.sum(), 100 * S.nlargest(len(S) // 1000).sum() / S.sum()))
ch = nuc.groupby('id')[['all_W', 'all_S']].sum(); L.append('\nchromosome totals water vs skin pearson %.4f' % pearsonr(ch.all_W, ch.all_S)[0])
t = nuc.assign(fold_W=nuc.all_W / nuc.all_W.mean(), fold_S=nuc.all_S / nuc.all_S.mean()); t['log2_W_over_S'] = np.log2((t.fold_W + .01) / (t.fold_S + .01))
pd.set_option('display.width', 200)
L.append('\ntop 15 water bins\n' + t.nlargest(15, 'fold_W')[['id', 's', 'all_W', 'all_S', 'q30_W', 'fold_W', 'fold_S', 'log2_W_over_S']].round(2).to_string())
t[(t.fold_W >= 50) | (t.fold_S >= 50)].round(3).to_csv(os.path.join(HERE, '../results/zebrafish_hot_bins.tsv'), sep='\t', index=False)
# tables behind Figure 6d: the bins with at least ten times the mean in either library, and all 1-Mb windows
t[(t.fold_W >= 10) | (t.fold_S >= 10)][['id', 's', 'all_W', 'all_S', 'fold_W', 'fold_S']].round(3).to_csv(os.path.join(HERE, '../results/zebrafish_dense_bins.tsv'), sep='\t', index=False)
w = nuc.assign(w=nuc.s // 1000000).groupby(['id', 'w'], sort=False).agg(bins=('s', 'size'), all_W=('all_W', 'sum'), all_S=('all_S', 'sum')).reset_index()
w['fold_W'] = w.all_W / w.bins / nuc.all_W.mean(); w['fold_S'] = w.all_S / w.bins / nuc.all_S.mean()
w.round(4).to_csv(os.path.join(HERE, '../results/zebrafish_windows_1Mb.tsv'), sep='\t', index=False)
open(os.path.join(HERE, '../results/zebrafish_water_vs_skin.txt'), 'w').write('\n'.join(L) + '\n'); print('\n'.join(L))
