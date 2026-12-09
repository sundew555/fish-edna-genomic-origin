#!/usr/bin/env bash
# 下载参考基因组（已下载且 md5 相符的跳过）并建 Bowtie2 索引（已建好的跳过）。脚本在 remap/。
set -euo pipefail
source "$(dirname "$0")/config.sh"; export DATA_ROOT; mkdir -p "$DATA_ROOT/logs"
O="$SCRIPT_DIR/remap"
R="$DATA_ROOT/ref/raw"                       # 被关机打断的半截下载：md5 不符就删掉重下
for f in "$R"/*_genomic.fna.gz; do [ -e "$f" ] || continue; c="$R/$(basename "$f" | cut -d_ -f1,2)_md5checksums.txt"
  [ -s "$c" ] && [ "$(grep "/$(basename "$f")\$" "$c" | cut -d' ' -f1)" = "$(md5sum "$f" | cut -d' ' -f1)" ] || rm -f "$f"; done
"$O/01_download_refs.sh"
for s in CC CI MP; do [ -s "$DATA_ROOT/index/$s/chromosomes.rev.2.bt2" ] && [ -s "$DATA_ROOT/ref/$s/bins_1kb.bed" ] || "$O/03_build_ref.sh" $s yes 6; done
echo "refs done $(date '+%F %T')"
