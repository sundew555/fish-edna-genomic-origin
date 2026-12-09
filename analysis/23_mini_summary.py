"""公共数据小参考比对的汇总：线粒体平均深度、rDNA 单元各区段中位深度及其与线粒体之比。用法：23_mini_summary.py 鱼种标签 数据集标签"""
import os, sys, statistics as st
R = os.path.expanduser(os.environ.get('DATA_ROOT', '~/work/edna_revision_2612')); sp, ds = sys.argv[1:3]; M = f'{R}/pubmini/{sp}'; O = f'{M}/{ds}'
dep = {}
for l in open(O + '/pooled.depth.tsv'):
    c, p, d = l.split(); dep.setdefault(c, []).append(int(d))
for l in open(M + '/mini.fa.fai'):                      # 一条 reads 都没比上的序列，深度记 0
    c, n = l.split('\t')[:2]; dep.setdefault(c, [0] * int(n))
mt = [k for k in dep if k.startswith('mito_')][0]; r = dep['rDNA45S']; ft = {}
for l in open(M + '/unit.features.tsv'):
    _, a, b, s, n = l.split(); ft.setdefault(n, (int(a), int(b)))
segs = [('18S', *ft['18S_rRNA'])]
if '5_8S_rRNA' in ft:
    segs += [('ITS1', ft['18S_rRNA'][1] + 1, ft['5_8S_rRNA'][0] - 1), ('5.8S', *ft['5_8S_rRNA'])]
    its2_end = min(ft['5_8S_rRNA'][1] + 400, len(r)); segs.append(('ITS2(first 400 bp after 5.8S)', ft['5_8S_rRNA'][1] + 1, its2_end))
    if '28S_rRNA' in ft: segs.append(('28S(rest)', its2_end + 1, ft['28S_rRNA'][1]))
else: segs.append(('28S', *ft['28S_rRNA']))
mtd = st.mean(dep[mt]); mtmed = st.median(dep[mt]); nr = sum(int(l.split('\t')[1]) for l in open(O + '/counts.tsv')); L = []
cnt = [l.rstrip('\t\n').split('\t') for l in open(O + '/counts.tsv')]; rd = sum(int(c[2]) for c in cnt); md = sum(int(c[3]) for c in cnt)
pc = __import__('collections').defaultdict(int, {(a, b.split('_')[0]): int(c) for a, b, c in (l.split() for l in open(O + '/pooled.counts.tsv'))})
L.append(f'# {sp} / {ds}: files {len(cnt)}, reads {nr}; all alignments: rDNA {rd}, mito {md}; mismatch<=3%: rDNA {pc[("id97", "rDNA45S")]}, mito {pc[("id97", "mito")]}; depths below use mismatch<=3% only; mito mean depth {mtd:.2f} (median {mtmed:.0f}), mito covered {100 * sum(1 for x in dep[mt] if x) / len(dep[mt]):.0f}%')
L.append('segment\tstart\tend\tmedian_depth\tmean_depth\tx_mito(mean/mean)')
for n, a, b in segs:
    x = r[a - 1:b]; x = x[50:-50] if len(x) > 300 else x
    if not x: continue
    L.append(f'{n}\t{a}\t{b}\t{st.median(x):.1f}\t{st.mean(x):.2f}\t{(st.mean(x) / mtd if mtd else float("nan")):.2f}')
L.append('per file (reads, rDNA reads, mito reads): ' + '; '.join(f'{c[0]} {c[1]} {c[2]} {c[3]}' for c in cnt))
open(O + '/summary.txt', 'w').write('\n'.join(L) + '\n'); print('\n'.join(L))
