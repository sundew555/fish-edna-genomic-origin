#!/usr/bin/env bash
# Count reads per bin: bedtools coverage -counts, i.e. the number of alignments overlapping each
# bin (each mate of a pair counted separately; a read spanning two bins counts in both).
# Unmapped records are ignored by bedtools, so the mapped-only BAM gives the same counts as the
# full BAM.
#
# usage: bin_counts.sh REF_DIR SAMPLE.mapped.bam OUT.bin_counts.tsv
# output columns: sequence id, start (0-based), end, reads
set -euo pipefail
REF=$1 BAM=$2 OUT=$3
bedtools coverage -a "$REF/bins.bed" -b "$BAM" -counts > "$OUT"
echo "$(wc -l < "$OUT") bins, $(awk '{s+=$4} END{print s}' "$OUT") read-bin overlaps -> $OUT"
