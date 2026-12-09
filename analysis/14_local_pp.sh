#!/usr/bin/env bash
# 本机队列（可续跑）：高体鳑鲏深测文库 PP 按原流程重比对（保留 MAPQ）。参考基因组（未发表，含索引）从 Mac mini 取回。排在鲫队列之后。
set -euo pipefail
source "$(dirname "$0")/config.sh"; activate_env
MAC=${MAC:?set MAC=user@host of the remote worker}; REF="$DATA_ROOT/refs/PP"; mkdir -p "$REF"
[ -e "$REF/DONE" ] || { rsync -a --partial $MAC:/Volumes/data/work/edna_jy_pp/refs/PP/ "$REF/" && [ -s "$REF/index/ref.rev.2.bt2" ] && touch "$REF/DONE"; }
until grep -q "CRUCIAN QUEUE DONE" "$DATA_ROOT/logs/crucian.log" 2>/dev/null; do sleep 300; done
TRIM_THREADS=5 bash "$PROJ_DIR/scripts/trim_map_chunked.sh" PP "$DATA_ROOT/raw/PP/PP.raw_1.fastq.gz" "$DATA_ROOT/raw/PP/PP.raw_2.fastq.gz" "$REF" "$DATA_ROOT/bam" "$PROJ_DIR/adapters/TruSeq3-PE.fa" "${T:-20}"
"$SCRIPT_DIR/02_bam_mapq_bins.sh" "$DATA_ROOT/bam/PP/PP.mapped.bam" "$DATA_ROOT/bins_mapq/PP_bt2" 14
echo "PP QUEUE DONE $(date '+%F %T')"
