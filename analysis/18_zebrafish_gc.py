"""斑马鱼水样/皮肤组织密度比与窗口 GC 含量的关系：检验两者热点差异是否来自建库的 GC 偏好。"""
import os, sys
import numpy as np, pandas as pd
from scipy.stats import spearmanr
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from importlib import import_module
load = import_module('07_mapq_summary').load
R = os.path.expanduser(os.environ.get('DATA_ROOT', '~/work/edna_revision_2612')); D = R + '/mac_post/bins'
w, _ = load(D + '/ZF_Water', D + '/ZF.fai'); s, _ = load(D + '/ZF_Skin', D + '/ZF.fai')
gc = pd.read_csv(R + '/refs/ZF/gc_1kb.tsv', sep='\t', names=['id', 's', 'gc', 'N'])
m = w.merge(s, on=['id', 's'], suffixes=('_W', '_S')).merge(gc, on=['id', 's']); m = m[(m.id != 'NC_002333.2') & (m.N < 100)]
m['fW'] = m.all_W / m.all_W.mean(); m['fS'] = m.all_S / m.all_S.mean()
ok = m[(m.all_W >= 20) & (m.all_S >= 20)].copy(); ok['lr'] = np.log2(ok.fW / ok.fS); L = []
L.append('bins %d; spearman(log2 water/skin, GC) = %.3f' % (len(ok), spearmanr(ok.lr, ok.gc)[0]))
ok['gcb'] = (ok.gc * 100).round().clip(25, 55); t = ok.groupby('gcb').lr.agg(['size', 'median']); L.append('median log2(water/skin) by GC%:\n' + t[t['size'] > 500].round(2).T.to_string())
ok['res'] = ok.lr - ok.groupby('gcb').lr.transform('median'); L.append('sd of log2 ratio: raw %.3f, after GC correction %.3f; expected from counting noise %.3f' % (ok.lr.std(), ok.res.std(), (1.4427 * np.sqrt(1 / ok.all_W + 1 / ok.all_S)).mean()))
h = ok[(ok.fW >= 10) | (ok.fS >= 10)]
L.append('hot bins (>=10x in either, n=%d): GC median %.2f (genome %.2f); log2 ratio raw median %.2f IQR %.2f..%.2f; GC-corrected median %.2f IQR %.2f..%.2f; within 2-fold raw %.0f%% corrected %.0f%%' % (
    len(h), h.gc.median(), ok.gc.median(), h.lr.median(), h.lr.quantile(.25), h.lr.quantile(.75), h.res.median(), h.res.quantile(.25), h.res.quantile(.75), 100 * (h.lr.abs() <= 1).mean(), 100 * (h.res.abs() <= 1).mean()))
L.append('hot bins: spearman(log2 ratio, GC) = %.3f' % spearmanr(h.lr, h.gc)[0])
open(os.path.join(HERE, '../results/zebrafish_gc.txt'), 'w').write('\n'.join(L) + '\n'); print('\n'.join(L))
