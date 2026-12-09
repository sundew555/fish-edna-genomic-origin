#!/usr/bin/env bash
# Download a genome assembly (FASTA + GFF3 annotation, if NCBI has one) and a mitogenome
# (FASTA + GenBank) from NCBI.
#
# usage: fetch_reference.sh -a ASSEMBLY_ACCESSION [-m MITO_ACCESSION] -o OUT_DIR
#   e.g.  fetch_reference.sh -a GCF_018340385.1 -m NC_001606.1 -o refs/common_carp
# outputs: OUT_DIR/genome.fna.gz, OUT_DIR/genomic.gff.gz (if available),
#          OUT_DIR/mito.fasta, OUT_DIR/mito.gb
# Needs the NCBI Datasets CLI (`datasets`) and curl.
set -euo pipefail
ACC="" MT="" OUT=""
while getopts "a:m:o:h" o; do
  case $o in a) ACC=$OPTARG ;; m) MT=$OPTARG ;; o) OUT=$OPTARG ;; *) sed -n '2,9p' "$0"; exit 1 ;; esac
done
[ -n "$ACC" ] && [ -n "$OUT" ] || { sed -n '2,9p' "$0"; exit 1; }
mkdir -p "$OUT"; TMP=$(mktemp -d "$OUT/.dl.XXXXXX")

datasets download genome accession "$ACC" --include genome,gff3 --filename "$TMP/pkg.zip"
unzip -q -o "$TMP/pkg.zip" -d "$TMP"
FNA=$(find "$TMP" -name '*_genomic.fna' | head -1)
[ -n "$FNA" ] || { echo "no genome FASTA in the download for $ACC"; exit 1; }
gzip -c "$FNA" > "$OUT/genome.fna.gz"
GFF=$(find "$TMP" -name '*.gff' | head -1)
if [ -n "$GFF" ]; then gzip -c "$GFF" > "$OUT/genomic.gff.gz"; else echo "note: NCBI has no annotation for $ACC"; fi
rm -r "$TMP"

if [ -n "$MT" ]; then
  E="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=$MT&retmode=text"
  curl -fsSL --retry 5 -o "$OUT/mito.fasta" "$E&rettype=fasta"
  sleep 1
  curl -fsSL --retry 5 -o "$OUT/mito.gb" "$E&rettype=gb"
fi
ls -l "$OUT"
