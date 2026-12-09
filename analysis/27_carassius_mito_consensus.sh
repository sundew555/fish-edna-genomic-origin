#!/usr/bin/env bash
# 鲫属两个文库的线粒体 reads 与 C. auratus 参考线粒体（NC_002079.1）有分歧，端到端比对可能漏掉一部分 reads，
# 使线粒体深度偏低、rDNA/线粒体比值偏高。这里不引入外部序列，直接由每个文库自己的 reads 重建线粒体共有序列：
# 第 1 轮用局部比对（容忍分歧）比到参考并取共有序列，第 2 轮以该共有序列为参考再取一次；
# 然后把同一段原始 reads 按原设置（bowtie2 端到端默认参数）比到"45S 单元 + 重建线粒体"，与原结果比较。
# 可续跑。用法：27_carassius_mito_consensus.sh 标签 段R1 段R2      （标签 JY 或 CA60，原结果在 rdna/标签_raw）
set -euo pipefail
source "$(dirname "$0")/config.sh"; activate_env
S=$1 R1=$2 R2=$3; MT=NC_002079.1; OLD="$DATA_ROOT/rdna/${S}_raw"; O="$DATA_ROOT/rdna/${S}_cons"; mkdir -p "$O"; T=${T:-8}
samtools faidx "$OLD/mini.fa" $MT > "$O/round0.fa"
for r in 1 2; do p=$((r - 1))
  if [ ! -s "$O/round$r.fa" ]; then
    bowtie2-build -q "$O/round$p.fa" "$O/round$p" > /dev/null
    mode=$([ $r = 1 ] && echo "--very-sensitive-local" || echo "--end-to-end")
    bowtie2 -p $T --no-unal $mode -x "$O/round$p" -U "$R1","$R2" 2> "$O/round$r.bowtie2.log" | samtools sort -m 1G -o "$O/round$r.bam" -
    # 共有序列：每个位点取多数碱基；深度不足 3 的位点沿用上一轮的碱基（-a 输出全长，N 再用上一轮序列回填）
    samtools consensus -a -m simple -c 0.5 -d 3 --show-ins yes --show-del no -o "$O/round$r.raw.fa" "$O/round$r.bam"
    python3 - "$O/round$p.fa" "$O/round$r.raw.fa" "$O/round$r.fa.tmp" "$S" <<'PY'
import sys
def rd(f): return ''.join(l.strip() for l in open(f) if not l.startswith('>'))
a, b = rd(sys.argv[1]), rd(sys.argv[2]).upper()
if len(a) == len(b): b = ''.join(x if y == 'N' else y for x, y in zip(a, b))      # 无插入缺失时逐位回填
open(sys.argv[3], 'w').write('>mito_%s\n' % sys.argv[4] + '\n'.join(b[i:i + 70] for i in range(0, len(b), 70)) + '\n')
PY
    mv "$O/round$r.fa.tmp" "$O/round$r.fa"
  fi
done
if [ ! -s "$O/depth.tsv" ]; then
  { samtools faidx "$OLD/mini.fa" rDNA45S; cat "$O/round2.fa"; } > "$O/mini.fa"; bowtie2-build -q "$O/mini.fa" "$O/mini" > /dev/null
  bowtie2 -p $T --no-unal -x "$O/mini" -U "$R1","$R2" 2> "$O/bowtie2.log" | samtools sort -m 1G -o "$O/mini.bam.tmp" - && mv "$O/mini.bam.tmp" "$O/mini.bam"
  samtools depth -a "$O/mini.bam" > "$O/depth.tsv.tmp" && mv "$O/depth.tsv.tmp" "$O/depth.tsv"
fi
python3 - "$S" "$OLD" "$O" <<'PY'
import sys, statistics as st
s, old, new = sys.argv[1:]
def dep(f):
    d = {}
    for l in open(f):
        c, p, x = l.split(); d.setdefault(c, []).append(int(x))
    return d
def rd(f): return ''.join(l.strip() for l in open(f) if not l.startswith('>')).upper()
a, b = dep(old + '/depth.tsv'), dep(new + '/depth.tsv'); ma = st.mean(a['NC_002079.1']); mb = st.mean(b['mito_' + s])
r0, r2 = rd(new + '/round0.fa'), rd(new + '/round2.fa')
diff = sum(x != y for x, y in zip(r0, r2)) if len(r0) == len(r2) else -1
segs = [(501, 2361, '18S_rRNA'), (2362, 3245, 'ITS1+5.8S+ITS2'), (3246, 7321, '28S_rRNA')]
out = ['sample\tmito_len_ref\tmito_len_cons\tsubstitutions_vs_ref\tdivergence_%\tmito_depth_ref\tmito_depth_cons\tdepth_ratio_cons/ref',
       f'{s}\t{len(r0)}\t{len(r2)}\t{diff}\t{100 * diff / len(r0):.2f}\t{ma:.1f}\t{mb:.1f}\t{mb / ma:.3f}', 'sample\tsegment\trDNA_median_depth\tx_mito_ref\tx_mito_cons']
for lo, hi, n in segs:
    xa = st.median(a['rDNA45S'][lo - 1 + 75:hi - 75]); xb = st.median(b['rDNA45S'][lo - 1 + 75:hi - 75])
    out.append(f'{s}\t{n}\t{xb:.0f}\t{xa / ma:.2f}\t{xb / mb:.2f}')
print('\n'.join(out)); open(new + '/consensus_summary.tsv', 'w').write('\n'.join(out) + '\n')
PY
