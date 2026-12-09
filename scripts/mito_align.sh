#!/usr/bin/env bash
# Optional: align the trimmed reads to the mitogenome alone (Bowtie2 --sensitive), the approach
# used for the per-gene mitochondrial counts in the paper. Compared with counting on the
# mitochondrial sequence of the whole-genome alignment (the default in run_all.sh), this also
# counts reads from nuclear mitochondrial insertions (NUMTs) and from mitochondrial reads that the
# whole-genome alignment placed elsewhere, so per-gene counts are somewhat higher.
#
# usage: mito_align.sh -s SAMPLE -m mito.fasta -o OUT_DIR [-t THREADS] [-p]
#   reads are taken from OUT_DIR/SAMPLE/clean/ (written by trim_and_map.sh)
#   -p  align clean_1/clean_2 as pairs (default: as two sets of single-end reads)
# output: OUT_DIR/SAMPLE/SAMPLE.mito.bam(.bai), SAMPLE.mito.bowtie2.log
set -euo pipefail
S="" MITO="" OUT="" T=8 PAIRED=no
while getopts "s:m:o:t:ph" o; do
  case $o in
    s) S=$OPTARG ;; m) MITO=$OPTARG ;; o) OUT=$OPTARG ;; t) T=$OPTARG ;; p) PAIRED=yes ;;
    *) sed -n '2,14p' "$0"; exit 1 ;;
  esac
done
[ -n "$S" ] && [ -n "$MITO" ] && [ -n "$OUT" ] || { sed -n '2,14p' "$0"; exit 1; }
D="$OUT/$S"; C="$D/clean"; mkdir -p "$D/mito_index"
zcat -f "$MITO" | awk '/^>/{print $1; next}{print}' > "$D/mito_index/mito.fa"
bowtie2-build "$D/mito_index/mito.fa" "$D/mito_index/mito" > /dev/null 2>&1
if [ "$PAIRED" = yes ]; then IN=(-1 "$C/$S.clean_1.fastq.gz" -2 "$C/$S.clean_2.fastq.gz")
else IN=(-U "$C/$S.clean_1.fastq.gz" -U "$C/$S.clean_2.fastq.gz"); fi
bowtie2 -p "$T" -x "$D/mito_index/mito" --no-unal --sensitive "${IN[@]}" 2> "$D/$S.mito.bowtie2.log" \
  | samtools sort -o "$D/$S.mito.bam" -
samtools index "$D/$S.mito.bam"
echo "$S: $(grep -m1 'overall alignment rate' "$D/$S.mito.bowtie2.log") (mitogenome only)"
