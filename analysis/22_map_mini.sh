#!/usr/bin/env bash
# 把若干 fastq（.gz，本地文件）逐个比到某鱼种的"rDNA 单元 + 线粒体"小参考，可续跑（每个文件一个 BAM）。
# 用法：22_map_mini.sh 鱼种标签 数据集标签 fastq...     产物：$DATA_ROOT/pubmini/鱼种标签/数据集标签/{<文件名>.bam, counts.tsv, pooled.depth.tsv}
set -euo pipefail
source "$(dirname "$0")/config.sh"; activate_env
SP=$1 DS=$2; shift 2; M="$DATA_ROOT/pubmini/$SP"; O="$M/$DS"; mkdir -p "$O"
[ -s "$M/mini.1.bt2" ] || bowtie2-build -q "$M/mini.fa" "$M/mini" > /dev/null
for f in "$@"; do b=$(basename "$f" | sed 's/\.cap\.fq\.gz$//; s/\.f\(ast\)\?q\.gz$//'); [ -s "$O/$b.bam" ] && continue
  bowtie2 -p ${T:-12} --no-unal -x "$M/mini" -U "$f" 2> "$O/$b.bowtie2.log" | samtools sort -m 1G -o "$O/$b.bam.tmp" - && mv "$O/$b.bam.tmp" "$O/$b.bam" && samtools index "$O/$b.bam"
done
for b in "$O"/*.bam; do case $(basename $b) in pooled*) continue;; esac; echo -e "$(basename $b .bam)\t$(grep -m1 'reads; of these' ${b%.bam}.bowtie2.log | cut -d' ' -f1)\t$(samtools idxstats $b | awk '$1!="*"{printf "%s\t", $3}')"; done > "$O/counts.tsv"
# 公共水样里有大量其他真核生物，它们的保守 18S/28S 以及近缘鱼的线粒体会错配着比上来；只保留错配 ≤3% 的 reads（rDNA 与线粒体同一标准）
samtools merge -f "$O/pooled.all.bam" $(ls "$O"/*.bam | grep -v pooled) && samtools view -b -e '[NM] <= 0.03 * qlen' "$O/pooled.all.bam" > "$O/pooled.bam" && samtools index "$O/pooled.bam"
samtools depth -a "$O/pooled.bam" > "$O/pooled.depth.tsv"; samtools depth -a "$O/pooled.all.bam" > "$O/pooled.all.depth.tsv"
{ samtools idxstats "$O/pooled.bam" | awk '$1!="*"{print "id97\t"$1"\t"$3}'; samtools index "$O/pooled.all.bam"; samtools idxstats "$O/pooled.all.bam" | awk '$1!="*"{print "all\t"$1"\t"$3}'; } > "$O/pooled.counts.tsv"
python3 "$SCRIPT_DIR/23_mini_summary.py" "$SP" "$DS"
