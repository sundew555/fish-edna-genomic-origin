#!/usr/bin/env bash
# 按 1 kb 窗口统计 BAM 中的主比对读数，分三档：全部、MAPQ>=1、MAPQ>=30；不去重。
# 读段按起点和（起点+读长-1）落入的窗口各计一次（与 bedtools coverage -counts 的重叠计数一致，忽略 indel/软剪切）。
# 可续跑：每条序列一个输出，先写 .tmp 再改名。用法：02_bam_mapq_bins.sh IN.bam OUT_DIR [并行数]
set -euo pipefail
source "$(dirname "$0")/config.sh"; activate_env
BAM=$1 OUT=$2 J=${3:-14}; mkdir -p "$OUT"
one() { c=$1; [ -s "$OUT/$c.tsv" ] && return 0
  samtools view -F 0x904 "$BAM" "$c" | mawk -v c="$c" 'BEGIN{OFS="\t"} {lo=int(($4-1)/1000); hi=int(($4+length($10)-2)/1000); q=$5;
      a[lo]++; if(q>=1)b[lo]++; if(q>=30)d[lo]++; if(hi>lo){a[hi]++; if(q>=1)b[hi]++; if(q>=30)d[hi]++}; if(lo>m)m=lo; if(hi>m)m=hi}
      END{for(i=0;i<=m;i++) if(a[i]) print c,i*1000,a[i],b[i]+0,d[i]+0}' > "$OUT/$c.tsv.tmp" && mv "$OUT/$c.tsv.tmp" "$OUT/$c.tsv"; }
export -f one; export BAM OUT
samtools idxstats "$BAM" | awk '$3>0{print $1}' | xargs -P "$J" -I{} bash -c 'one {}'
touch "$OUT/DONE"; echo "done $(date '+%F %T')"
