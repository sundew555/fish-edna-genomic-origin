#!/usr/bin/env bash
# 交叉比对检验（R3-4）：超过线粒体密度的核窗口里的 reads，与参考的错配率分布，对比线粒体 reads 和核背景 reads。
# 若热点 reads 来自非目标生物（保守 rDNA 交叉比对），错配应明显偏多。同时导出热点 reads 供 Kraken2 分类。
# 用法：08_hot_bin_identity.sh 标签 BAM 计数目录 fai 线粒体ID
set -euo pipefail
source "$(dirname "$0")/config.sh"; activate_env
S=$1 BAM=$2 BINS=$3 FAI=$4 MTID=$5; O="$DATA_ROOT/hot/$S"; mkdir -p "$O"
MTLEN=$(awk -v m=$MTID '$1==m{print $2}' "$FAI"); MTN=$(awk '{s+=$3} END{print s}' "$BINS/$MTID.tsv")
cat "$BINS"/*.tsv | awk -v m=$MTID -v thr=$(echo "$MTN $MTLEN" | awk '{print $1/$2*1000}') 'BEGIN{OFS="\t"} $1!=m && $3>thr{print $1,$2,$2+1000,$3}' | sort -k1,1 -k2,2n > "$O/hot.bed"
nm() { awk '{for(i=12;i<=NF;i++) if($i~/^NM:i:/){n=substr($i,6)+0; r=n/length($10); b=(n==0)?"0":(r<=0.02?"<=2%":(r<=0.05?"2-5%":">5%")); c[b]++; t++}} END{printf "n=%d", t; split("0 <=2% 2-5% >5%",o," "); for(i=1;i<=4;i++) printf "\t%s:%.3f", o[i], c[o[i]]/t; print ""}'; }
echo -e "$S\thot_bins=$(wc -l < "$O/hot.bed")"
echo -ne "$S\tmito\t"; samtools view "$BAM" $MTID | nm
echo -ne "$S\thot_nuclear\t"; samtools view -L "$O/hot.bed" "$BAM" | nm
echo -ne "$S\tbackground_nuclear\t"; samtools view -s 7.02 "$BAM" | awk -v m=$MTID '$3!=m' | nm
samtools view -b -L "$O/hot.bed" "$BAM" | samtools fasta -n - 2>/dev/null | awk 'NR%2==1{h=$0} NR%2==0{print h"_"NR; print}' | head -n 80000 > "$O/hot_reads.fa"
