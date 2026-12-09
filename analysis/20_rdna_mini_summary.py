"""小参考（45S rDNA 单元 + 线粒体）深度汇总：斑马鱼水样与皮肤组织、公共大西洋鲑养殖水（15 个 run 合并）。
x_mito = 区段中位深度 / 线粒体平均深度；x_nuclear = 区段中位深度 / 核平均深度（约等于每单倍体基因组拷贝数）。"""
import os, sys, glob, statistics as st
HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.expanduser(os.environ.get('DATA_ROOT', '~/work/edna_revision_2612')); M = R + '/mac_post'
def depth(f):
    d = {}
    for l in open(f):
        c, p, x = l.split(); d.setdefault(c, []).append(int(x))
    return d
def nuclear(dirs, fai, mt, skip=()):
    skip = set(skip); n = 0
    for d in dirs:
        for f in glob.glob(d + '/*.tsv'):
            for l in open(f):
                x = l.split('\t')
                if x[0] != mt and (x[0], x[1]) not in skip: n += int(x[2])
    nlen = sum(int(l.split()[1]) for l in open(fai) if l.split()[0] != mt)
    return n, n / 1.15 * 145 / nlen          # 跨窗口 reads 计了两次（约 15%）；平均读长按 145 bp
def report(lab, dep, mt, nucd, segs, L):
    mtd = st.mean(dep[mt]); L.append(f'{lab}\tmito_mean_depth\t{mtd:.2f}\tnuclear_mean_depth\t{nucd:.4f}\tmito/nuclear\t{mtd / nucd:.0f}')
    L.append('sample\tunit\tsegment\tstart\tend\tmedian_depth\tx_mito\tx_nuclear')
    for u, a, b, n in segs:
        x = dep[u][a - 1:b]; x = x[75:-75] if len(x) > 400 else x; m = st.median(x); L.append(f'{lab}\t{u}\t{n}\t{a}\t{b}\t{m:.1f}\t{m / mtd:.3f}\t{m / nucd:.0f}')
L = ['# 斑马鱼：A = 5 号染色体上的 45S 单元（NC_133180.1:142586-150354），B = NC_133182.1:63661839-63668047 上的另一型单元']
zf = [('rDNA45S_A', 501, 2385, '18S'), ('rDNA45S_A', 2386, 2663, 'ITS1'), ('rDNA45S_A', 2817, 7269, 'ITS2+28S'),
      ('rDNA45S_B', 501, 2438, '18S'), ('rDNA45S_B', 2439, 2892, 'ITS1'), ('rDNA45S_B', 3046, 5709, 'ITS2+28S')]
for s in ('Water', 'Skin'):
    f = f'{M}/rdna_ZF/{s}.depth.tsv'
    if os.path.exists(f): report('ZF_' + s, depth(f), 'NC_002333.2', nuclear([f'{M}/bins/ZF_{s}'], M + '/bins/ZF.fai', 'NC_002333.2')[1], zf, L)
f = M + '/rdna_SS/pooled.depth.tsv'
if os.path.exists(f):
    skip = [tuple(l.split()) for l in open(R + '/refs/SS/polyGC_bins.tsv')]
    n_all, _ = nuclear(glob.glob(M + '/bins/pub_*'), M + '/bins/SS.fai', 'NC_001960.1'); n, nucd = nuclear(glob.glob(M + '/bins/pub_*'), M + '/bins/SS.fai', 'NC_001960.1', skip)
    L.append(f'# 大西洋鲑养殖水（PRJNA1233203，15 个 run 合并）。核 reads {n_all}，去掉含 ≥20 bp G/C 均聚物的 {len(skip)} 个窗口（poly-G 假 reads）后 {n}')
    report('Salmon_RAS', depth(f), 'NC_001960.1', nucd, [('rDNA45S', 501, 2334, '18S'), ('rDNA45S', 2335, 2910, 'ITS1'), ('rDNA45S', 3064, 3600, 'ITS2'), ('rDNA45S', 3601, 6229, '28S')], L)
    d = depth(f); L.append('topbin(poly-G) median depth\t%.0f' % st.median(d['topbin']))
    L.append('rDNA unit depth profile (500 bp medians): ' + ' '.join(str(int(st.median(d['rDNA45S'][i:i + 500]))) for i in range(0, len(d['rDNA45S']), 500)))
    L.append('mito depth profile (1 kb medians): ' + ' '.join(str(int(st.median(d['NC_001960.1'][i:i + 1000]))) for i in range(0, len(d['NC_001960.1']), 1000)))
open(os.path.join(HERE, '../results/rdna_mini_zebrafish_salmon.txt'), 'w').write('\n'.join(L) + '\n'); print('\n'.join(L))
