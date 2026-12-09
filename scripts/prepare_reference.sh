#!/usr/bin/env bash
# Build a mapping reference from a genome assembly (+ mitogenome): the selected sequences with
# headers reduced to their IDs, a sequence table (id, label, type, length), fixed-width bins and
# a Bowtie2 index.
#
# usage: prepare_reference.sh -g genome.fna[.gz] -o REF_DIR [-m mito.fasta] [-l ids.txt] [-u]
#                             [-b BIN_SIZE] [-t THREADS] [-n]
#   -g  genome assembly FASTA (plain or gzipped), e.g. the NCBI *_genomic.fna.gz
#   -o  output directory (created)
#   -m  mitogenome FASTA, appended if its ID is not already in the assembly
#   -l  file with the sequence IDs to keep, in order (default: chromosomes + mitogenome)
#   -u  also keep unplaced scaffolds/contigs (ignored with -l)
#   -b  bin size in bp (default 1000)
#   -t  threads for bowtie2-build (default 8)
#   -n  do not build the Bowtie2 index
#
# outputs in REF_DIR: ref.fa(.fai), seq_info.tsv, bins.bed, index/ref.*.bt2
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

GENOME="" OUT="" MITO="" LIST="" UNPLACED="" BIN=1000 T=8 INDEX=yes
while getopts "g:o:m:l:ub:t:nh" o; do
  case $o in
    g) GENOME=$OPTARG ;; o) OUT=$OPTARG ;; m) MITO=$OPTARG ;; l) LIST=$OPTARG ;;
    u) UNPLACED=--keep-unplaced ;; b) BIN=$OPTARG ;; t) T=$OPTARG ;; n) INDEX=no ;;
    *) sed -n '2,20p' "$0"; exit 1 ;;
  esac
done
[ -n "$GENOME" ] && [ -n "$OUT" ] || { sed -n '2,20p' "$0"; exit 1; }
mkdir -p "$OUT/index"

# all sequences (assembly + mitogenome if missing), headers kept for classification
zcat -f "$GENOME" > "$OUT/all.fa"
MITO_ARGS=()
if [ -n "$MITO" ]; then
  MT_ID=$(zcat -f "$MITO" | head -1 | sed 's/^>//; s/[[:space:]].*//')
  MITO_ARGS=(--mito-id "$MT_ID")
  grep -q "^>$MT_ID\([[:space:]]\|$\)" "$OUT/all.fa" || zcat -f "$MITO" >> "$OUT/all.fa"
fi
grep '^>' "$OUT/all.fa" > "$OUT/headers.txt"
python3 "$SCRIPT_DIR/make_seq_info.py" "$OUT/headers.txt" "$OUT/seq_info.tmp" "$OUT/selected.txt" \
  "${MITO_ARGS[@]}" ${LIST:+--list "$LIST"} $UNPLACED

# extract in the selected order; samtools faidx writes the header as the ID only
samtools faidx "$OUT/all.fa"
samtools faidx "$OUT/all.fa" -r "$OUT/selected.txt" > "$OUT/ref.fa"
samtools faidx "$OUT/ref.fa"
rm -f "$OUT/all.fa" "$OUT/all.fa.fai" "$OUT/headers.txt"

# sequence table with lengths
awk 'BEGIN{FS=OFS="\t"} NR==FNR{len[$1]=$2; next} FNR==1{print $0,"length"; next} {print $0,len[$1]}' \
  "$OUT/ref.fa.fai" "$OUT/seq_info.tmp" > "$OUT/seq_info.tsv"
rm -f "$OUT/seq_info.tmp"

# bins [0,B),[B,2B),...; the last bin of each sequence ends at the sequence end
awk -v b="$BIN" 'BEGIN{OFS="\t"}{for(s=0;s<$2;s+=b){e=s+b; if(e>$2)e=$2; print $1,s,e}}' \
  "$OUT/ref.fa.fai" > "$OUT/bins.bed"
echo "$BIN" > "$OUT/bin_size.txt"
echo "$(wc -l < "$OUT/ref.fa.fai") sequences, $(wc -l < "$OUT/bins.bed") bins of $BIN bp"

if [ "$INDEX" = yes ] && [ ! -s "$OUT/index/ref.1.bt2" ] && [ ! -s "$OUT/index/ref.1.bt2l" ]; then
  bowtie2-build --threads "$T" "$OUT/ref.fa" "$OUT/index/ref" > "$OUT/index/bowtie2-build.log" 2>&1
  echo "Bowtie2 index built"
fi
