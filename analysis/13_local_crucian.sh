#!/usr/bin/env bash
# 本机队列（可续跑）：鲫参考基因组（与论文同一序列清单）→ "鲤鱼 60 Gb"文库（线粒体鉴定为鲫属）比对到鲫参考（样本名 CA60）
# → 鲫深测文库 JY 按原流程重比对（保留 MAPQ）→ 各自按 MAPQ 三档统计 1 kb 窗口。
set -euo pipefail
source "$(dirname "$0")/config.sh"; activate_env
REPO="$PROJ_DIR"; REF="$DATA_ROOT/refs/JY"; SRC="$DATA_ROOT/ref/JY_src"; mkdir -p "$SRC" "$REF"
if [ ! -s "$REF/index/ref.rev.2.bt2" ] || [ ! -e "$REF/DONE" ]; then
  [ -s "$SRC/genome.fna.gz" ] || bash "$REPO/scripts/fetch_reference.sh" -a GCF_003368295.1 -o "$SRC"
  zcat "$REPO/paper/bin_counts/JY.bin_counts_1kb.tsv.gz" | awk 'NR>1 && !s[$1]++{print $1}' | grep -v '^id$' > "$SRC/ids.txt"
  rm -rf "$REF/index"; bash "$REPO/scripts/prepare_reference.sh" -g "$SRC/genome.fna.gz" -o "$REF" -l "$SRC/ids.txt" -t 8 && touch "$REF/DONE"
fi
CHUNK="$PROJ_DIR/scripts/trim_map_chunked.sh"; AD="$PROJ_DIR/adapters/TruSeq3-PE.fa"; CL="$CC60_DIR/1_从原始数据到比对文件/CleanData"
mkdir -p "$DATA_ROOT/bam/CA60"; [ -e "$DATA_ROOT/bam/CA60/split" ] || ln -s "$DATA_ROOT/bam/CC60/split" "$DATA_ROOT/bam/CA60/split"   # 复用已切好的段
TRIM_THREADS=5 bash "$CHUNK" CA60 "$CL/CC.cleaned_1.fastq.gz" "$CL/CC.cleaned_2.fastq.gz" "$REF" "$DATA_ROOT/bam" "$AD" "${T:-20}"
"$SCRIPT_DIR/02_bam_mapq_bins.sh" "$DATA_ROOT/bam/CA60/CA60.mapped.bam" "$DATA_ROOT/bins_mapq/CA60_bt2" 14
echo "CA60 DONE $(date '+%F %T')"
until grep -q "fetch JY PP done" "$DATA_ROOT/logs/fetch_jy_pp.log" 2>/dev/null || [ -s "$DATA_ROOT/raw/PP/PP.raw_1.fastq.gz.md5" ]; do sleep 120; done   # JY 下载完（PP 开始下）即可
TRIM_THREADS=5 bash "$CHUNK" JY "$DATA_ROOT/raw/JY/JY.raw_1.fastq.gz" "$DATA_ROOT/raw/JY/JY.raw_2.fastq.gz" "$REF" "$DATA_ROOT/bam" "$AD" "${T:-20}"
"$SCRIPT_DIR/02_bam_mapq_bins.sh" "$DATA_ROOT/bam/JY/JY.mapped.bam" "$DATA_ROOT/bins_mapq/JY_bt2" 14
echo "CRUCIAN QUEUE DONE $(date '+%F %T')"
