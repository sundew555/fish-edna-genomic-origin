#!/usr/bin/env bash
# Run the whole pipeline for every sample in a sample sheet.
#
# usage: run_all.sh -i samples.tsv -o OUT_DIR [-t THREADS] [-b BIN_SIZE] [-u] [-M] [-p]
#   -i  tab-separated sample sheet with a header line and the columns
#         sample  r1  r2  reference  genome  mito_fasta  mito_genbank  gff  adapters
#       reference: a name for the reference; samples with the same name share one reference
#       genome: assembly FASTA(.gz); mito_fasta / mito_genbank / gff / adapters may be "-"
#       (adapters "-" = adapters/TruSeq3-PE.fa; relative paths are relative to the sheet)
#   -o  output directory
#   -t  threads (default 8)
#   -b  bin size in bp (default 1000)
#   -u  keep unplaced scaffolds in the reference (default: chromosomes + mitogenome)
#   -M  count mitochondrial genes on a separate mitogenome-only alignment (as in the paper)
#       instead of on the mitogenome of the whole-genome alignment
#   -p  with -M, align the mitogenome reads as pairs
#
# output: OUT_DIR/refs/<reference>/, OUT_DIR/<sample>/ (BAM, logs, bin counts, summaries) and
#         OUT_DIR/comparison.tsv (all samples side by side)
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; SD="$HERE/scripts"
SHEET="" OUT="" T=8 BIN=1000 UNPLACED="" MITO_SEP=no MITO_PAIRED=""
while getopts "i:o:t:b:uMph" o; do
  case $o in
    i) SHEET=$OPTARG ;; o) OUT=$OPTARG ;; t) T=$OPTARG ;; b) BIN=$OPTARG ;; u) UNPLACED=-u ;;
    M) MITO_SEP=yes ;; p) MITO_PAIRED=-p ;; *) sed -n '2,22p' "$0"; exit 1 ;;
  esac
done
[ -n "$SHEET" ] && [ -n "$OUT" ] || { sed -n '2,22p' "$0"; exit 1; }
SHEET_DIR="$(cd "$(dirname "$SHEET")" && pwd)"
abs() { case $1 in -|"") echo "" ;; /*) echo "$1" ;; *) echo "$SHEET_DIR/$1" ;; esac; }
mkdir -p "$OUT"; OUT="$(cd "$OUT" && pwd)"
SUMMARIES=()

while IFS=$'\t' read -r S R1 R2 REFNAME GENOME MFA MGB GFF ADP _; do
  [ "$S" = sample ] || [ -z "$S" ] || [ "${S:0:1}" = "#" ] && continue
  R1=$(abs "$R1"); R2=$(abs "$R2"); GENOME=$(abs "$GENOME"); MFA=$(abs "$MFA"); MGB=$(abs "$MGB")
  GFF=$(abs "$GFF"); ADP=$(abs "$ADP")
  REF="$OUT/refs/$REFNAME"
  echo "=== $S ($(date '+%F %T'))"
  if [ ! -s "$REF/bins.bed" ]; then
    bash "$SD/prepare_reference.sh" -g "$GENOME" -o "$REF" ${MFA:+-m "$MFA"} -b "$BIN" -t "$T" $UNPLACED
  fi
  if [ ! -s "$OUT/$S/$S.mapped.bam.bai" ]; then
    bash "$SD/trim_and_map.sh" -s "$S" -1 "$R1" -2 "$R2" -r "$REF" -o "$OUT" -t "$T" ${ADP:+-a "$ADP"}
  fi
  bash "$SD/bin_counts.sh" "$REF" "$OUT/$S/$S.mapped.bam" "$OUT/$S/$S.bin_counts.tsv"
  MG=()
  if [ -n "$MGB" ]; then
    MT_ID=$(awk -F'\t' '$3=="mito"{print $1}' "$REF/seq_info.tsv")
    if [ "$MITO_SEP" = yes ] && [ -n "$MFA" ]; then
      bash "$SD/mito_align.sh" -s "$S" -m "$MFA" -o "$OUT" -t "$T" $MITO_PAIRED
      MBAM="$OUT/$S/$S.mito.bam"
    else
      MBAM="$OUT/$S/$S.mapped.bam"
    fi
    python3 "$SD/mito_genes.py" --bam "$MBAM" --genbank "$MGB" ${MT_ID:+--contig "$MT_ID"} -o "$OUT/$S/$S.mito_genes.tsv"
    MG=(--mito-genes "$OUT/$S/$S.mito_genes.tsv")
  fi
  python3 "$SD/summarize.py" --sample "$S" --ref "$REF" --bins "$OUT/$S/$S.bin_counts.tsv" --outdir "$OUT/$S" \
    --flagstat "$OUT/$S/$S.flagstat" --trimlog "$OUT/$S/$S.trimmomatic.log" --bowtie2-log "$OUT/$S/$S.bowtie2.log" \
    "${MG[@]}" ${GFF:+--gff "$GFF"}
  SUMMARIES+=("$OUT/$S/$S.summary.tsv")
done < "$SHEET"

python3 "$SD/compare_samples.py" "$OUT/comparison.tsv" "${SUMMARIES[@]}" > /dev/null
echo "done: $OUT/comparison.tsv"
