#!/bin/bash
# Step 5 (local): 1-kb bin read counts, exactly as the original:
#   bedtools coverage -a bins.bed -b sorted.bam -counts   (no MAPQ filter)
# The BAM returned from the Mac contains mapped reads only (-F 4); bedtools ignores unmapped
# records anyway (verified on a toy BAM), so counts are identical to using the full BAM.
# usage: 05_bins.sh <SAMPLE> <ADAPTER_SET>
set -euo pipefail
source "$(dirname "$0")/config.sh"; activate_env
S=$1; SET=$2
BAM="$DATA_ROOT/bam/$SET/$S.mapped.sorted.bam"; OUT="$DATA_ROOT/bins/$SET"; mkdir -p "$OUT" "$RESULTS_DIR/bin_counts/$SET"
bedtools coverage -a "$DATA_ROOT/ref/$S/bins_1kb.bed" -b "$BAM" -counts > "$OUT/$S.bin_counts_1kb.txt"
gzip -c "$OUT/$S.bin_counts_1kb.txt" > "$RESULTS_DIR/bin_counts/$SET/$S.bin_counts_1kb.txt.gz"
echo "$S $SET bins: $(wc -l < "$OUT/$S.bin_counts_1kb.txt")"
