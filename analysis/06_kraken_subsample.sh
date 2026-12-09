#!/usr/bin/env bash
# Kraken2（core_nt 库，内存映射）给每个文库的 100 万对 reads 子样本做物种分类，回答"非目标 reads 是什么"（R3-4、R3-7）。
# 子样本取文件第 200 万–300 万对（避开文件头），Kraken2 用其中前 25 万对。可续跑：有 report 的样本跳过。
set -euo pipefail
source "$(dirname "$0")/config.sh"; source "$HOME/miniconda3/etc/profile.d/conda.sh"; conda activate kraken2
DB=${KRAKEN_DB:-$HOME/db/kraken2/k2_core_nt}; O="$DATA_ROOT/kraken"; mkdir -p "$O"
CL="$CC60_DIR/1_从原始数据到比对文件/CleanData"; RAW="$DATA_ROOT/raw"
run() { s=$1 r1=$2 r2=$3; [ -s "$O/$s.report" ] && return 0; [ -s "$r1" ] || { echo "skip $s (no reads)"; return 0; }
  for k in 1 2; do eval f=\$r$k; [ -s "$O/$s.sub_$k.fq" ] || { zcat "$f" | sed -n '8000001,12000000p' > "$O/$s.sub_$k.fq.tmp" || true; mv "$O/$s.sub_$k.fq.tmp" "$O/$s.sub_$k.fq"; }; done
  for k in 1 2; do head -n 1000000 "$O/$s.sub_$k.fq" > "$O/$s.k_$k.fq"; done   # 内存映射很慢，Kraken2 只用前 25 万对
  kraken2 --db "$DB" --memory-mapping --threads ${T:-4} --paired --confidence 0.1 --report "$O/$s.report.tmp" --output "$O/$s.out.tmp" "$O/$s.k_1.fq" "$O/$s.k_2.fq" 2> "$O/$s.log"
  mv "$O/$s.out.tmp" "$O/$s.out"; mv "$O/$s.report.tmp" "$O/$s.report"; echo "$s done $(date '+%F %T')"; }
run CC "$RAW/鲤鱼/下机数据/CC.raw_1.fastq.gz" "$RAW/鲤鱼/下机数据/CC.raw_2.fastq.gz"
run CI "$RAW/草鱼/下机数据/CI.raw_1.fastq.gz" "$RAW/草鱼/下机数据/CI.raw_2.fastq.gz"
run MP "$RAW/青鱼/下机数据/MP.raw_1.fastq.gz" "$RAW/青鱼/下机数据/MP.raw_2.fastq.gz"
run CC60 "$CL/CC.cleaned_1.fastq.gz" "$CL/CC.cleaned_2.fastq.gz"
run JY "$RAW/JY/JY.raw_1.fastq.gz" "$RAW/JY/JY.raw_2.fastq.gz"
run PP "$RAW/PP/PP.raw_1.fastq.gz" "$RAW/PP/PP.raw_2.fastq.gz"
echo "KRAKEN DONE $(date '+%F %T')"
