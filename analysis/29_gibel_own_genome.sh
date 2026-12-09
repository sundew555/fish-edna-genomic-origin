#!/usr/bin/env bash
# 银鲫文库比对到银鲫自己的基因组（GCF_023724105.1，carGib1.2-hapl.c，50 条染色体 + 线粒体 NC_014177.1），样本名 GC60。
# 本机与第二台机器（MAC=user@host）同时跑，分块、可断点续跑：中断后在本机重跑同一命令即可。
#   1 下载参考并建 Bowtie2 索引（本机）      2 把后 MAC_CHUNKS 段的 reads、索引、脚本传到远端并在远端后台启动
#   3 本机跑其余各段（远端的段用 claim 目录占住）  4 等远端跑完，拉回各段结果，合并 BAM、汇总 flagstat
#   5 按 MAPQ 三档统计 1 kb 窗口读数
# 段文件复用 CC60 已切好的 split/（同一文库）。远端长任务 10 线程。
set -euo pipefail
source "$(dirname "$0")/config.sh"; activate_env
MAC=${MAC:?set MAC=user@host of the remote worker}; RROOT=${RROOT:-work/edna_gibel_2612}; RENV=${RENV:-\$HOME/work/edna_remap_2610/env}
S=GC60; ACC=GCF_023724105.1; MT=NC_014177.1; NMAC=${MAC_CHUNKS:-6}
REF="$DATA_ROOT/refs/GC"; SRC="$DATA_ROOT/ref/GC_src"; D="$DATA_ROOT/bam/$S"; K="$D/chunks"; SP="$DATA_ROOT/bam/CC60/split"
CHUNK="$PROJ_DIR/scripts/trim_map_chunked.sh"; AD="$PROJ_DIR/adapters/TruSeq3-PE.fa"
mkdir -p "$SRC" "$REF" "$K" "$DATA_ROOT/logs"; [ -e "$D/split" ] || ln -s "$SP" "$D/split"
log() { echo "[$(date '+%F %T')] $S: $*"; }

# 2a. 远端的段：最后 NMAC 段；先占住（已完成或已占的不动），并在建索引的同时传 reads
mapfile -t ALL < <(ls "$SP"/r1_*.fq.gz | sed 's/.*r1_//; s/.fq.gz//')
MC=("${ALL[@]: -$NMAC}")
for i in "${MC[@]}"; do [ -e "$K/$i.DONE" ] || { mkdir -p "$K/$i.claim"; [ -s "$K/$i.claim/owner" ] || echo remote > "$K/$i.claim/owner"; }; done
push_reads() {
  ssh -o ConnectTimeout=20 "$MAC" "mkdir -p $RROOT/bam/$S/split $RROOT/bam/$S/chunks $RROOT/scripts $RROOT/adapters $RROOT/refs/GC/index $RROOT/logs"
  for i in "${MC[@]}"; do [ -e "$K/$i.DONE" ] || rsync -a --partial "$SP/r1_$i.fq.gz" "$SP/r2_$i.fq.gz" "$MAC:$RROOT/bam/$S/split/"; done
  rsync -a "$CHUNK" "$MAC:$RROOT/scripts/"; rsync -a "$AD" "$MAC:$RROOT/adapters/"
  ssh "$MAC" "touch $RROOT/bam/$S/split/DONE"
}
push_reads > "$DATA_ROOT/logs/gc60_push.log" 2>&1 & PUSH=$!

# 1. 参考与索引（半成品索引删掉重建）
if [ ! -e "$REF/DONE" ]; then
  [ -s "$SRC/genome.fna.gz" ] && [ -s "$SRC/mito.fasta" ] || bash "$PROJ_DIR/scripts/fetch_reference.sh" -a $ACC -m $MT -o "$SRC"
  rm -rf "$REF/index"; bash "$PROJ_DIR/scripts/prepare_reference.sh" -g "$SRC/genome.fna.gz" -m "$SRC/mito.fasta" -o "$REF" -t "${T_BUILD:-24}" && touch "$REF/DONE"
fi
log "reference ready: $(wc -l < "$REF/seq_info.tsv") rows in seq_info"

# 2b. 传索引并在远端启动（已在跑或已跑完则不重复）
wait $PUSH
remote_left() { for i in "${MC[@]}"; do [ -e "$K/$i.DONE" ] || echo "$i"; done; }
if [ -n "$(remote_left)" ]; then
  rsync -a --partial "$REF/index/" "$MAC:$RROOT/refs/GC/index/"
  ssh "$MAC" "cd $RROOT && { pgrep -f '[t]rim_map_chunked.sh $S' > /dev/null || grep -q GC60_REMOTE_DONE logs/gc60.log 2>/dev/null || \
    nohup sh -c 'export JAVA_HOME=$RENV/lib/jvm PATH=$RENV/bin:$RENV/lib/jvm/bin:/opt/homebrew/bin:\$PATH; TRIM_THREADS=2 bash scripts/trim_map_chunked.sh $S x x refs/GC bam adapters/TruSeq3-PE.fa 10 && echo GC60_REMOTE_DONE' >> logs/gc60.log 2>&1 & }"
  log "remote started on chunks: ${MC[*]}"
fi

# 3. 本机的段
run_local() { CLAIM_DIR="$K" CLAIM_ID=local TRIM_THREADS=${TRIM_THREADS:-6} bash "$CHUNK" $S x x "$REF" "$DATA_ROOT/bam" "$AD" "${T:-22}"; }
run_local

# 4. 等远端，拉回，合并
while [ -n "$(remote_left)" ]; do
  rsync -a --partial --include='*.DONE' --include='*.mapped.bam' --include='*.flagstat' --include='*.log' --exclude='*' "$MAC:$RROOT/bam/$S/chunks/" "$D/remote_chunks/" 2>/dev/null || true
  for i in $(remote_left); do
    if [ -e "$D/remote_chunks/$i.DONE" ]; then cp "$D/remote_chunks/$i".{mapped.bam,flagstat,bowtie2.log,trimmomatic.log} "$K/"; touch "$K/$i.DONE"; rm -rf "$K/$i.claim"; log "chunk $i: from remote"; fi
  done
  [ -z "$(remote_left)" ] || sleep 60
done
run_local
"$SCRIPT_DIR/02_bam_mapq_bins.sh" "$D/$S.mapped.bam" "$DATA_ROOT/bins_mapq/${S}_bt2" 14
echo "GC60 OWN GENOME DONE $(date '+%F %T')"
