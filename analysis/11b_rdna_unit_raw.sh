#!/usr/bin/env bash
# 鲫的 45S rDNA 只在未挂载的 scaffold 上（论文参考只用 50 条染色体，rDNA reads 因此没被比上），所以这里直接用原始 reads：
# 取一个切段（1300 万对）比到"45S 单元（NW_020524557.1:9337-17157）+ 线粒体"小参考，核平均深度按该段占全库的比例折算。
# 用法：11b_rdna_unit_raw.sh 标签 段R1 段R2 全库窗口计数目录 全库reads总数(flagstat in total)
set -euo pipefail
source "$(dirname "$0")/config.sh"; activate_env
S=$1 R1=$2 R2=$3 BINS=$4 TOTAL=$5; MT=NC_002079.1; O="$DATA_ROOT/rdna/${S}_raw"; mkdir -p "$O"; SRC="$DATA_ROOT/ref/JY_src"
[ -s "$SRC/genome.fna" ] || { zcat "$SRC/genome.fna.gz" > "$SRC/genome.fna.tmp" && mv "$SRC/genome.fna.tmp" "$SRC/genome.fna" && samtools faidx "$SRC/genome.fna"; }
if [ ! -s "$O/depth.tsv" ]; then
  { samtools faidx "$SRC/genome.fna" NW_020524557.1:9337-17157 | sed '1s/.*/>rDNA45S/'; samtools faidx "$SRC/genome.fna" $MT; } > "$O/mini.fa"; bowtie2-build -q "$O/mini.fa" "$O/mini" > /dev/null
  bowtie2 -p ${T:-6} --no-unal -x "$O/mini" -U "$R1","$R2" 2> "$O/bowtie2.log" | samtools sort -m 1G -o "$O/mini.bam.tmp" - && mv "$O/mini.bam.tmp" "$O/mini.bam"
  samtools depth -a "$O/mini.bam" > "$O/depth.tsv.tmp" && mv "$O/depth.tsv.tmp" "$O/depth.tsv"
fi
N=$(grep -m1 'reads; of these' "$O/bowtie2.log" | cut -d' ' -f1); NUC=$(cat "$BINS"/*.tsv | awk -v m=$MT '$1!=m{s+=$3} END{print s}'); NLEN=$(awk -v m=$MT '$1!=m{s+=$2} END{print s}' "$DATA_ROOT/refs/JY/ref.fa.fai")
python3 - "$S" "$O" "$NUC" "$NLEN" "$N" "$TOTAL" <<'PY'
import sys, statistics as st
s, o, nuc, nlen, n, tot = sys.argv[1:]; frac = float(n) / float(tot); dep = {}
for l in open(o + '/depth.tsv'):
    c, p, d = l.split(); dep.setdefault(c, []).append(int(d))
r = dep['rDNA45S']; mtd = st.mean(dep['NC_002079.1']); nucd = float(nuc) / 1.15 * 145 / float(nlen) * frac
segs = [(501, 2361, '18S_rRNA'), (2362, 3245, 'ITS1+5.8S+ITS2'), (3246, 7321, '28S_rRNA')]      # 注释坐标换算到单元上
out = [f'{s}\tsubsample_fraction\t{frac:.4f}\tmito_mean_depth\t{mtd:.1f}\tnuclear_mean_depth\t{nucd:.3f}\tmito/nuclear\t{mtd / nucd:.0f}', 'sample\tsegment\tstart\tend\tmedian_depth\tx_mito\tx_nuclear']
for a, b, nme in segs:
    x = r[a - 1 + 75:b - 75]; m = st.median(x); out.append(f'{s}\t{nme}\t{a}\t{b}\t{m:.0f}\t{m / mtd:.2f}\t{m / nucd:.0f}')
print('\n'.join(out)); open(o + '/rdna_summary.tsv', 'w').write('\n'.join(out) + '\n')
PY
