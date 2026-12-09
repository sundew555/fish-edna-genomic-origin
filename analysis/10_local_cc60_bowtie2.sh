#!/usr/bin/env bash
# 本机：用论文同一套流程（Trimmomatic TruSeq3 + Bowtie2 默认 end-to-end，可断点续跑）重新比对鲤鱼 60 Gb 独立文库（CC60）。
# 中断后重跑同一命令即可（已完成的段会跳过）。然后按 MAPQ 三档统计 1 kb 窗口读数。
set -euo pipefail
source "$(dirname "$0")/config.sh"; activate_env
IDX="$DATA_ROOT/index/CC/chromosomes"; REF="$DATA_ROOT/refs/CC"; mkdir -p "$REF/index" "$DATA_ROOT/logs"
until [ -s "$IDX.rev.2.bt2" ] && ! pgrep -f "bowtie2-build.*index/CC/" > /dev/null; do sleep 60; done   # 等索引建完
for f in "$IDX".*.bt2; do ln -sf "$f" "$REF/index/ref.${f#"$IDX".}"; done
CHUNK="$PROJ_DIR/scripts/trim_map_chunked.sh"; CL="$CC60_DIR/1_从原始数据到比对文件/CleanData"
TRIM_THREADS=${TRIM_THREADS:-5} bash "$CHUNK" CC60 "$CL/CC.cleaned_1.fastq.gz" "$CL/CC.cleaned_2.fastq.gz" "$REF" "$DATA_ROOT/bam" \
    "$PROJ_DIR/adapters/TruSeq3-PE.fa" "${T:-20}"
"$SCRIPT_DIR/02_bam_mapq_bins.sh" "$DATA_ROOT/bam/CC60/CC60.mapped.bam" "$DATA_ROOT/bins_mapq/CC60_bt2" 14
echo "CC60 ALL DONE $(date '+%F %T')"
