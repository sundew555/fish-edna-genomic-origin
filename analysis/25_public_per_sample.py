"""公共养殖水样逐样本表（文章 Figure 7、Table S5 的数据）。

调 24_mini_per_run.py 重算每个 run 的 ITS 与线粒体 reads（错配 <= 3%），并入样本类型，
输出 results/public_per_sample_all.tsv 和 results/public_group_summary.tsv。
口径：ITS + 线粒体 >= 10 条 reads 的样本才算"可评估"；线粒体 < 5 条时比值只能给下限，
此时用 0.5 条线粒体 reads 的伪计数算比值并标记 lower_bound。
用法：25_public_per_sample.py
"""
import os, subprocess, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, '..', 'results')
R = os.path.expanduser(os.environ.get('DATA_ROOT', '~/work/edna_revision_2612'))
SETS = ['SS', 'open_all', 'SA', 'open_all', 'OM', 'open_all', 'RT', 'aquarium', 'IP', 'deep', 'ON', 'deep',
        'PH', 'deep', 'AR', 'deep', 'AA', 'deep', 'MS', 'deep', 'CA', 'deep']
# 物种：英文名、拉丁名、BioProject
SP = {'SS': ('Atlantic salmon', 'Salmo salar', 'PRJEB81272'), 'SA': ('Gilthead sea bream', 'Sparus aurata', 'PRJEB81273'),
      'OM': ('Rainbow trout', 'Oncorhynchus mykiss', 'PRJNA1514947'), 'RT': ('Whale shark', 'Rhincodon typus', 'PRJNA417313'),
      'IP': ('Channel catfish', 'Ictalurus punctatus', 'PRJNA1001320'), 'ON': ('Nile tilapia', 'Oreochromis niloticus', 'PRJEB53918'),
      'PH': ('Striped catfish', 'Pangasianodon hypophthalmus', 'PRJEB53918'), 'AR': ('Sturgeon', 'Acipenser sp.', 'PRJNA1076357'),
      'AA': ('European eel', 'Anguilla anguilla', 'PRJNA1076357'), 'MS': ('Largemouth bass', 'Micropterus salmoides', 'PRJNA623738'),
      'CA': ('Crucian carp', 'Carassius sp.', 'PRJNA1345524')}
# 没有逐样本标签的数据集：整个数据集一个类型
FIXED = {'RT': ('aquarium', 'Aquarium tank'), 'IP': ('tank', 'Rearing tanks'), 'ON': ('pond', 'Ponds'), 'PH': ('pond', 'Ponds'),
         'AR': ('ras', 'Recirculating system'), 'AA': ('ras', 'Recirculating system'), 'MS': ('pond', 'Pond'),
         'CA': ('tank', 'Experimental rearing system')}


def classify(sp, st):
    """(system, group label)；system: closed / open / other"""
    if sp == 'SS':
        if st.startswith('SCOTLAND'): return 'closed', 'Hatchery tanks, Scotland'
        if st.endswith('NO3 SW'): return 'open', 'Sea-site seawater, Norway (NO3)'
        return 'other', 'Other farm samples, Norway'
    if sp == 'SA':
        return ('closed', 'Farm tanks and seawater, Italy') if st.startswith('SIT') else ('closed', 'Farm tanks, Greece')
    if sp == 'OM':
        return 'open', {'outlet water': 'Flow-through farm, outlet', 'inlet water': 'Flow-through farm, inlet',
                        'river water': 'River'}.get(st, st)
    return 'closed', FIXED[sp][1]


def main():
    out = subprocess.run([sys.executable, os.path.join(HERE, '24_mini_per_run.py')] + SETS, capture_output=True, text=True, check=True).stdout
    rows = [l.split('\t') for l in out.strip().split('\n')[1:]]
    d = pd.DataFrame(rows, columns=['sp', 'dataset', 'run', 'reads', 'ITS_reads', 'mito_reads', '_'])[['sp', 'run', 'reads', 'ITS_reads', 'mito_reads']]
    d[['ITS_reads', 'mito_reads']] = d[['ITS_reads', 'mito_reads']].astype(int)
    st0 = pd.read_csv(os.path.join(RES, 'public_open_vs_closed_per_run.tsv'), sep='\t').rename(columns={'species': 'sp'})
    st = st0[['sp', 'run', 'sample_type']]
    d = d.merge(st, on=['sp', 'run'], how='left'); d['sample_type'] = d.sample_type.fillna('')
    # 区段长度：ITS 与线粒体
    L = {}
    for sp in d.sp.unique():
        M = f'{R}/pubmini/{sp}'; ft = {}
        for l in open(M + '/unit.features.tsv'):
            _, a, b, s, n = l.split(); ft.setdefault(n, (int(a), int(b)))
        fai = {l.split('\t')[0]: int(l.split('\t')[1]) for l in open(M + '/mini.fa.fai')}; mt = [k for k in fai if k.startswith('mito_')][0]
        its = (ft['5_8S_rRNA'][0] - 1 - ft['18S_rRNA'][1]) + (min(ft['5_8S_rRNA'][1] + 400, fai['rDNA45S']) - ft['5_8S_rRNA'][1])
        L[sp] = (its, fai[mt])
    d['ITS_bp'] = d.sp.map(lambda s: L[s][0]); d['mito_bp'] = d.sp.map(lambda s: L[s][1])
    cl = [classify(s, t) for s, t in zip(d.sp, d.sample_type)]
    d['system'] = [c[0] for c in cl]; d['group'] = [c[1] for c in cl]
    d = d.merge(st0[['sp', 'run', 'sample_title']], on=['sp', 'run'], how='left')
    d['water'] = ~d.sample_title.fillna('').str.contains('SWAB')  # 拭子对照不是水样，不参与评估
    d['evaluable'] = d.water & ((d.ITS_reads + d.mito_reads) >= 10)
    d['lower_bound'] = d.evaluable & (d.mito_reads < 5)
    d['ratio'] = np.where(d.evaluable, (d.ITS_reads / d.ITS_bp) / (np.maximum(d.mito_reads, 0.5) / d.mito_bp), np.nan)
    d['species'] = d.sp.map(lambda s: SP[s][0]); d['latin'] = d.sp.map(lambda s: SP[s][1]); d['bioproject'] = d.sp.map(lambda s: SP[s][2])
    cols = ['species', 'latin', 'bioproject', 'run', 'sample_type', 'system', 'group', 'reads', 'ITS_reads', 'mito_reads', 'ITS_bp', 'mito_bp', 'ratio', 'lower_bound', 'evaluable', 'sp']
    d[cols].to_csv(os.path.join(RES, 'public_per_sample_all.tsv'), sep='\t', index=False, float_format='%.3f')
    e = d[d.evaluable]
    g = e.groupby(['species', 'group', 'system'], sort=False).agg(n=('ratio', 'size'), n_above_1=('ratio', lambda x: int((x > 1).sum())),
                                                                   median=('ratio', 'median'), min=('ratio', 'min'), max=('ratio', 'max'),
                                                                   ITS_reads=('ITS_reads', 'sum'), mito_reads=('mito_reads', 'sum')).reset_index()
    g['pooled_ratio'] = [(r.ITS_reads / L[e[e.species == r.species].sp.iloc[0]][0]) / (max(r.mito_reads, 0.5) / L[e[e.species == r.species].sp.iloc[0]][1]) for r in g.itertuples()]
    g.to_csv(os.path.join(RES, 'public_group_summary.tsv'), sep='\t', index=False, float_format='%.2f')
    print(g.to_string())
    for s in ('closed', 'other', 'open'):
        x = e[e.system == s]; print('  expected ITS reads at ratio 1 (median over samples): %.1f' % (x.mito_reads * x.ITS_bp / x.mito_bp).median()); print(s, 'samples', len(x), 'ratio>1', int((x.ratio > 1).sum()), 'species', x.species.nunique(), 'range %.2f-%.1f' % (x.ratio.min(), x.ratio.max()))
    print('runs screened in table', len(d), 'evaluable', len(e), 'lower bounds', int(e.lower_bound.sum()))


if __name__ == '__main__':
    main()
