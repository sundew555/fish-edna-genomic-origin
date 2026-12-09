#!/usr/bin/env bash
# Mac mini：论文 3 个小文库（CC CI MP）按原流程重新比对，保留带 MAPQ 的 mapped BAM，跑完拉回本机。
# 本脚本在本机运行：等云盘下载和参考序列就绪 → rsync 到 Mac → 远端后台跑 mac_pipeline.sh（10 线程）→ 轮询 → 拉回。可重跑。
set -euo pipefail
source "$(dirname "$0")/config.sh"
MAC=${MAC:?set MAC=user@host of the remote worker}; RROOT=/Volumes/data/work/edna_remap_2610; OLD="$SCRIPT_DIR/remap"
until grep -q "fetch done" "$DATA_ROOT/logs/fetch_raw.log" 2>/dev/null && [ -s "$DATA_ROOT/ref/MP/bins_1kb.bed" ]; do sleep 60; done
if grep -q MISMATCH "$DATA_ROOT/logs/fetch_raw.log"; then echo "原始数据 md5 不符，停止"; exit 1; fi
ssh $MAC "mkdir -p $RROOT/raw $RROOT/adapters $RROOT/scripts $RROOT/ref/{CC,CI,MP}"
rsync -a "$PROJ_DIR/adapters/TruSeq3-PE.fa" $MAC:$RROOT/adapters/truseq3.fa; rsync -a "$PROJ_DIR/adapters/MGI-PE.fa" $MAC:$RROOT/adapters/mgi.fa; rsync -a "$OLD/" $MAC:$RROOT/scripts/
for s in CC CI MP; do rsync -a --partial "$DATA_ROOT/ref/$s/chromosomes.fa" $MAC:$RROOT/ref/$s/; done
rsync -a --partial "$DATA_ROOT"/raw/*/下机数据/*.raw_?.fastq.gz $MAC:$RROOT/raw/
ssh $MAC "cd $RROOT && [ -e logs/small_libs.started ] || { mkdir -p logs; touch logs/small_libs.started; nohup sh -c 'bash scripts/mac_pipeline.sh \"CC:truseq3 CI:truseq3 MP:truseq3\"; echo SMALL_DONE' > logs/small_libs.log 2>&1 & }"
until ssh -o ConnectTimeout=20 $MAC "grep -q SMALL_DONE $RROOT/logs/small_libs.log" 2>/dev/null; do sleep 300; done
mkdir -p "$DATA_ROOT/bam/small"; rsync -a --partial $MAC:$RROOT/bam/truseq3/ "$DATA_ROOT/bam/small/"; rsync -a $MAC:$RROOT/logs/ "$DATA_ROOT/logs/mac/"
activate_env
for s in CC CI MP; do b=$(ls "$DATA_ROOT"/bam/small/$s*mapped*.bam | head -1); "$SCRIPT_DIR/02_bam_mapq_bins.sh" "$b" "$DATA_ROOT/bins_mapq/${s}_bt2" 8; done
echo "MAC SMALL LIBS DONE $(date '+%F %T')"
