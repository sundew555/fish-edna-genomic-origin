"""公共数据逐 run 的 ITS 与线粒体对比。只数错配 ≤3% 的 reads；ITS = ITS1 全长 + 5.8S 之后 400 bp（物种特异区，不含 18S/5.8S/28S）。
密度 = reads / 区段长度；比值 = ITS 密度 / 线粒体密度。用法：24_mini_per_run.py 鱼种标签 数据集标签 [更多 鱼种 数据集 ...]"""
import os, sys, glob, subprocess
R = os.path.expanduser(os.environ.get('DATA_ROOT', '~/work/edna_revision_2612')); HERE = os.path.dirname(os.path.abspath(__file__))
ST = os.path.expanduser('~/miniconda3/envs/edna_remap/bin/samtools'); rows = []
for sp, ds in zip(sys.argv[1::2], sys.argv[2::2]):
    M = f'{R}/pubmini/{sp}'; ft = {}
    for l in open(M + '/unit.features.tsv'):
        _, a, b, s, n = l.split(); ft.setdefault(n, (int(a), int(b)))
    fai = {l.split('\t')[0]: int(l.split('\t')[1]) for l in open(M + '/mini.fa.fai')}; mt = [k for k in fai if k.startswith('mito_')][0]
    its = [(ft['18S_rRNA'][1] + 1, ft['5_8S_rRNA'][0] - 1), (ft['5_8S_rRNA'][1] + 1, min(ft['5_8S_rRNA'][1] + 400, fai['rDNA45S']))]; L = sum(b - a + 1 for a, b in its)
    for bam in sorted(glob.glob(f'{M}/{ds}/*.bam')):
        run = os.path.basename(bam)[:-4]
        if run.startswith('pooled'): continue
        run = run.split('.')[-1] if run.startswith(sp + '.') else run
        tot = next((l.split()[0] for l in open(bam[:-4] + '.bowtie2.log') if 'reads; of these' in l), 'NA'); ni = nm = 0
        for l in subprocess.run([ST, 'view', '-e', '[NM] <= 0.03 * qlen', bam], capture_output=True, text=True).stdout.split('\n'):
            f = l.split('\t')
            if len(f) < 10: continue
            p = int(f[3]) + len(f[9]) // 2
            if f[2] == mt: nm += 1
            elif any(a <= p <= b for a, b in its): ni += 1
        di, dm = ni / L, nm / fai[mt]; rows.append((sp, ds, run, tot, ni, nm, f'{di / dm:.2f}' if nm >= 5 else ('>%.1f' % (di / (1 / fai[mt])) if ni >= 5 else 'NA')))
out = ['species\tdataset\trun\treads\tITS_reads\tmito_reads\tITS/mito_density'] + ['\t'.join(map(str, r)) for r in rows]
print('\n'.join(out))
