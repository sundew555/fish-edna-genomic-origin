"""零膨胀敏感性（R3-6）：核均值分母换成"非零窗口均值"、换窗口大小，看"比线粒体更密的核窗口"是否仍然存在；
并用泊松模型算：若核 reads 均匀分布，纯抽样噪声能产生多少个超过线粒体密度的窗口（期望值）。
输入：各物种 bin_counts_1kb.txt（id start end reads）。用法：05_zero_inflation.py [标签=路径 ...]，默认用本地已有的三种鱼原始计数。"""
import os, sys
import numpy as np, pandas as pd
from scipy.stats import poisson
HERE = os.path.dirname(os.path.abspath(__file__)); O = os.environ.get('ORIG_BINS', '.')   # folder with the original per-species bin-count tables
MT = {'NC_001606.1', 'NC_010288.1', 'NC_011141.1'}
sets = dict(a.split('=', 1) for a in sys.argv[1:]) or {k: f'{O}/{v}/01热图绘制（1kb）/01各个Bin_Reads数统计/results/bin_counts_1kb.txt' for k, v in (('CC', '鲤鱼'), ('CI', '草鱼'), ('MP', '青鱼'))}
rows = []
for lab, path in sets.items():
    d = pd.read_csv(path, sep='\t', names=['id', 's', 'e', 'n'])
    d = d[d.id.str.startswith(('NC_', 'CM')) | d.id.isin(MT)]           # 只留染色体和线粒体
    mt = d[d.id.isin(MT)]; nuc = d[~d.id.isin(MT)]
    mt_per_kb = mt.n.sum() / (mt.e - mt.s).sum() * 1000
    for w in (1, 5, 10, 50):
        g = nuc.assign(w=nuc.s // (w * 1000)).groupby(['id', 'w']).agg(n=('n', 'sum'), L=('e', lambda x: 0)).n if w > 1 else nuc.n
        thr = mt_per_kb * w; hot = g > thr; lam = g.mean()
        rows.append(dict(sample=lab, window_kb=w, nuc_reads=int(g.sum()), mt_reads=int(mt.n.sum()), nuc_per_Mb=round(nuc.n.sum() / len(nuc) * 1000, 1), mt_per_Mb=round(mt_per_kb * 1000),
                         zero_frac=round((g == 0).mean(), 3), mt_over_nuc_mean=round(thr / lam, 1), mt_over_nonzero_mean=round(thr / g[g > 0].mean(), 1),
                         windows_above_mt=int(hot.sum()), reads_in_them=int(g[hot].sum()), reads_in_them_over_mt=round(g[hot].sum() / mt.n.sum(), 2),
                         poisson_expected_above_mt=float(f'{len(g) * poisson.sf(thr, lam):.3g}'),
                         poisson_expected_above_mt_nonzero_lambda=float(f'{len(g) * poisson.sf(thr, g[g > 0].mean()):.3g}'),
                         max_window_reads=int(g.max()), max_over_mt_density=round(g.max() / thr, 1)))
out = pd.DataFrame(rows); pd.set_option('display.width', 250); print(out.T.to_string())
out.to_csv(os.path.join(HERE, '../results/zero_inflation_sensitivity.tsv'), sep='\t', index=False)
