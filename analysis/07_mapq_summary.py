"""各文库按 MAPQ 三档（全部 / >=1 / >=30）的窗口统计（R3-4、R3-7）：线粒体与核的绝对读数和密度、超过线粒体密度的核窗口数、
热点窗口对多重比对的依赖。输入 02_bam_mapq_bins.sh 的输出目录和参考 .fai。用法：07_mapq_summary.py 标签:计数目录:fai [...]"""
import glob, os, sys
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
MT = {'NC_001606.1', 'NC_010288.1', 'NC_011141.1', 'NC_002079.1', 'MW007386.1', 'NC_002333.2', 'MW007386.1'}
def load(d, fai):
    f = pd.read_csv(fai, sep='\t', header=None, usecols=[0, 1], names=['id', 'len'])
    f = f[f.id.str.match(r'^(NC_|CM|chr|Chr|MW|hap|h1|H1|scaffold|Super|LG)') | f.id.isin(MT)]
    uni = pd.DataFrame([(i, s) for i, L in zip(f.id, f.len) for s in range(0, L, 1000)], columns=['id', 's'])
    fs = [x for x in glob.glob(d + '/*.tsv') if os.path.getsize(x)]
    b = pd.concat([pd.read_csv(x, sep='\t', names=['id', 's', 'all', 'q1', 'q30']) for x in fs])
    m = uni.merge(b, on=['id', 's'], how='left').fillna(0); m[['all', 'q1', 'q30']] = m[['all', 'q1', 'q30']].astype(float)
    return m, f
if __name__ == '__main__':
    rows = []
    for a in sys.argv[1:]:
        lab, d, fai = a.split(':'); m, f = load(d, fai)
        ismt = m.id.isin(MT); nuc, mt = m[~ismt], m[ismt]; mtlen = f[f.id.isin(MT)].len.sum()
        top = {k: set(nuc[k].nlargest(30).index) for k in ('all', 'q1', 'q30')}
        hot_all = nuc['all'] > mt['all'].sum() / mtlen * 1000
        for k in ('all', 'q1', 'q30'):
            x = nuc[k]; thr = mt[k].sum() / mtlen * 1000; hot = x > thr
            rows.append(dict(sample=lab, mapq={'all': 'all', 'q1': '>=1', 'q30': '>=30'}[k], nuc_reads=int(x.sum()), mt_reads=int(mt[k].sum()),
                mt_share_pct=round(100 * mt[k].sum() / (x.sum() + mt[k].sum()), 3), nuc_per_Mb=round(x.sum() / len(x) * 1000, 1), mt_per_Mb=round(thr * 1000),
                mt_over_nuc=round(thr / x.mean(), 1) if x.mean() else np.nan, zero_frac=round((x == 0).mean(), 3), bins_above_mt=int(hot.sum()),
                reads_above_mt_over_mt=round(x[hot].sum() / max(mt[k].sum(), 1), 2), top30_shared_with_all=len(top[k] & top['all']),
                retained_in_allhot_bins=round(x[hot_all].sum() / max(nuc['all'][hot_all].sum(), 1), 3), retained_genome=round(x.sum() / max(nuc['all'].sum(), 1), 3)))
    out = pd.DataFrame(rows); pd.set_option('display.width', 250); print(out.to_string(index=False))
    out.to_csv(os.path.join(HERE, '../results/mapq_summary.tsv'), sep='\t', index=False)
