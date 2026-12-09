#!/usr/bin/env bash
# 不依赖组装的 45S rDNA 定量（回应 R3-4、R2-3）：把所有已比对的 reads 重新比到"一个 45S rDNA 转录单元 + 线粒体基因组"的小参考上，
# 所有 rDNA 拷贝的 reads 堆到同一个单元，直接比较 rDNA 单元深度、线粒体深度和核平均深度。ITS 是物种特异的，
# 若 ITS 深度与 18S/28S 相当，说明信号来自目标鱼而非其他真核生物的保守 rRNA。
# rDNA 单元：在读数最高的 300 个窗口附近用 barrnap 找 18S 与 28S 同链相邻的位点，取 18S 起点到 28S 终点。
# 可续跑。用法：11_rdna_unit.sh 标签 BAM 计数目录 参考fa 线粒体ID [单元来源标签]
set -euo pipefail
source "$(dirname "$0")/config.sh"; source "$HOME/miniconda3/etc/profile.d/conda.sh"
S=$1 BAM=$2 BINS=$3 FA=$4 MT=$5 U=${6:-$1}; O="$DATA_ROOT/rdna/$S"; UD="$DATA_ROOT/rdna/$U"; mkdir -p "$O"
if [ ! -s "$UD/unit.fa" ]; then conda activate edna_remap
  cat "$BINS"/*.tsv | awk -v m=$MT '$1!=m' | sort -k3,3nr | awk 'BEGIN{OFS="\t"} NR<=300{s=$2-15000; if(s<0)s=0; print $1,s,$2+16000,$3}' | sort -k1,1 -k2,2n | bedtools merge -i - -c 4 -o sum > "$UD/cand.bed"
  awk '{print $1":"$2+1"-"$3}' "$UD/cand.bed" | while read r; do samtools faidx "$FA" "$r" 2>/dev/null || true; done > "$UD/cand.fa"
  conda activate barrnap09; barrnap --kingdom euk --threads 4 --quiet "$UD/cand.fa" > "$UD/cand.gff"; conda activate edna_remap
  python3 - "$UD" <<'PY'
import sys, re, subprocess
d = sys.argv[1]; g = {}
for l in open(d + '/cand.gff'):
    if l.startswith('#'): continue
    f = l.split('\t'); n = re.search('Name=([^;]+)', f[8]).group(1)
    if 'partial' in f[8]: continue
    g.setdefault(f[0], []).append((int(f[3]), int(f[4]), f[6], n))
best = None
for c, fs in g.items():
    for a in fs:
        if a[3] != '18S_rRNA': continue
        for b in fs:
            if b[3] != '28S_rRNA' or b[2] != a[2]: continue
            lo, hi = (a[0], b[1]) if a[2] == '+' else (b[0], a[1])
            if 4000 < hi - lo < 14000 and (best is None or hi - lo < best[3] - best[2] + 0): best = best or (c, a[2], lo, hi)
if not best: sys.exit('no complete 18S..28S unit found')
c, st, lo, hi = best; lo = max(1, lo - 500); hi += 500                      # 两侧各带 500 bp（ETS / IGS 片段）
m = re.match(r'(.+):(\d+)-(\d+)$', c); reg = f'{m.group(1)}:{int(m.group(2)) + lo - 1}-{int(m.group(2)) + hi - 1}'
open(d + '/unit.region', 'w').write(f'{reg}\t{st}\n'); print('rDNA unit', reg, st, hi - lo + 1, 'bp')
PY
  read REG ST < "$UD/unit.region"
  if [ "$ST" = "-" ]; then samtools faidx -i "$FA" "$REG"; else samtools faidx "$FA" "$REG"; fi | sed '1s/.*/>rDNA45S/' > "$UD/unit.fa"
  conda activate barrnap09; barrnap --kingdom euk --quiet "$UD/unit.fa" | grep -v '^#' | awk 'BEGIN{OFS="\t"}{match($9,/Name=[^;]+/); print $1,$4,$5,substr($9,RSTART+5,RLENGTH-5)}' > "$UD/unit.features.tsv"; conda activate edna_remap
fi
conda activate edna_remap
if [ ! -s "$O/depth.tsv" ]; then
  { cat "$UD/unit.fa"; samtools faidx "$FA" "$MT"; } > "$O/mini.fa"; bowtie2-build -q "$O/mini.fa" "$O/mini" > /dev/null
  samtools fastq -@ 2 "$BAM" 2>/dev/null | bowtie2 -p ${T:-6} --no-unal -x "$O/mini" -U - 2> "$O/bowtie2.log" | samtools sort -@ 2 -m 1G -o "$O/mini.bam.tmp" - && mv "$O/mini.bam.tmp" "$O/mini.bam"
  samtools depth -a "$O/mini.bam" > "$O/depth.tsv.tmp" && mv "$O/depth.tsv.tmp" "$O/depth.tsv"
fi
NUC=$(cat "$BINS"/*.tsv | awk -v m=$MT '$1!=m{s+=$3} END{print s}'); NLEN=$(awk -v m=$MT '$1!=m && $1~/^(NC_|CM|chr|hap)/{s+=$2} END{print s}' "$FA.fai")
python3 - "$S" "$O" "$UD" "$NUC" "$NLEN" "$MT" <<'PY'
import sys, statistics as st
s, o, ud, nuc, nlen, mt = sys.argv[1:]; nuc = float(nuc); nlen = float(nlen)
dep = {}; 
for l in open(o + '/depth.tsv'):
    c, p, d = l.split(); dep.setdefault(c, []).append(int(d))
feats = [l.split('\t') for l in open(ud + '/unit.features.tsv').read().strip().split('\n')]
feats = sorted((int(a), int(b), n) for _, a, b, n in feats); r = dep['rDNA45S']
segs = []; prev = None
for a, b, n in feats:
    if prev and a - prev[1] > 50: segs.append((prev[1] + 1, a - 1, ('ITS1' if prev[2].startswith('18S') else 'ITS2' if prev[2].startswith('5_8S') else 'spacer')))
    segs.append((a, b, n)); prev = (a, b, n)
mtd = st.mean(dep[mt]); nucd = nuc / 1.15 * 145 / nlen          # 窗口计数把跨窗口的 reads 计了两次（约 15%）；平均读长按 145 bp
print(f'{s}\tmito_mean_depth\t{mtd:.1f}\tnuclear_mean_depth\t{nucd:.4f}\tmito/nuclear\t{mtd / nucd:.0f}')
out = [f'sample\tsegment\tstart\tend\tmedian_depth\tx_mito\tx_nuclear(copies per haploid genome)']
for a, b, n in segs:
    x = r[a - 1:b]; x = x[75:-75] if len(x) > 400 else x; m = st.median(x)
    out.append(f'{s}\t{n}\t{a}\t{b}\t{m:.0f}\t{m / mtd:.2f}\t{m / nucd:.0f}')
print('\n'.join(out)); open(o + '/rdna_summary.tsv', 'w').write('\n'.join(out) + '\n')
PY
