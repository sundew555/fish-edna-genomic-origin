"""qPCR 验证的统计改正（R2-5、R3-5）：以位点为独立观测（24 个位点的几何均值），不把技术重复当独立样本。
另给出：Spearman、去掉线粒体组、组内相关（检验"按读数分组挑点"是否撑起了相关）、位点水平 bootstrap 置信区间。"""
import os, sys
import numpy as np, pandas as pd
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__))
F = os.environ.get('QPCR_TIDY') or (sys.argv[1] if len(sys.argv) > 1 else 'tidy_qpcr_reads.csv')   # qPCR copies and reads per replicate (Table S3)
d = pd.read_csv(F).dropna(subset=['qpcr_copies', 'reads']); d = d[(d.qpcr_copies > 0) & (d.reads > 0)]
d['lq'], d['lr'] = np.log10(d.qpcr_copies), np.log10(d.reads)
loc = d.groupby(['group', 'sample']).agg(lq=('lq', 'mean'), lr=('lr', 'mean'), n=('lq', 'size'), sd=('lq', 'std')).reset_index()
rng = np.random.default_rng(1); rows = []
def rep(name, t):
    r, p = stats.pearsonr(t.lq, t.lr); rho, ps = stats.spearmanr(t.lq, t.lr)
    b = [stats.pearsonr(*t.iloc[rng.integers(0, len(t), len(t))][['lq', 'lr']].values.T)[0] for _ in range(5000)] if len(t) > 5 else [np.nan]
    rows.append(dict(set=name, n=len(t), pearson_r=round(r, 3), p=f'{p:.2g}', spearman=round(rho, 3), p_s=f'{ps:.2g}',
                     ci95=f'{np.nanpercentile(b, 2.5):.2f}–{np.nanpercentile(b, 97.5):.2f}'))
rep('技术重复当独立样本（原稿做法）', d)
rep('位点均值，全部位点', loc)
rep('位点均值，仅核位点', loc[~loc.group.str.startswith('m')])
rep('位点均值，仅核且读数>=50', loc[~loc.group.str.startswith('m') & (loc.lr >= np.log10(50))])
for g, t in loc.groupby('group'):
    if len(t) >= 4: rep('组内 ' + g, t)
out = pd.DataFrame(rows); print(out.to_string(index=False)); out.to_csv(os.path.join(HERE, '../results/qpcr_stats.tsv'), sep='\t', index=False)
s = stats.linregress(loc.lr, loc.lq); print('\n位点水平回归 log10(qPCR)=%.2f*log10(reads)%+.2f，斜率标准误 %.2f' % (s.slope, s.intercept, s.stderr))
print('技术重复 log10 标准差：中位 %.2f，最大 %.2f；位点数 %d' % (loc.sd.median(), loc.sd.max(), len(loc)))
print(loc.groupby('group')[['lr', 'lq']].mean().round(2).to_string())
