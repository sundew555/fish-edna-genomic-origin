#!/usr/bin/env bash
# Stage 3, reads: trim read pairs with the paper's Trimmomatic settings, one chunk at a time, resumable.
# Each chunk's outputs are written to a .tmp directory and renamed when complete; finished chunks are skipped.
# usage: stage3_trim.sh SAMPLE OUT_DIR ADAPTERS.fa THREADS CHUNK_NAME:R1:R2 [CHUNK_NAME:R1:R2 ...]
set -euo pipefail
S=$1 OUT=$2 AD=$3 T=$4; shift 4
export PATH="$HOME/miniconda3/envs/edna_remap/bin:$PATH"
mkdir -p "$OUT/$S"
for spec in "$@"; do
  IFS=: read -r name r1 r2 <<< "$spec"
  d="$OUT/$S/$name"
  [ -e "$d/DONE" ] && { echo "$S $name done"; continue; }
  tmp="$d.tmp"
  rm -rf "$tmp"; mkdir -p "$tmp"
  trimmomatic PE -threads "$T" -phred33 "$r1" "$r2" "$tmp/c1.fq.gz" "$tmp/u1.fq.gz" "$tmp/c2.fq.gz" "$tmp/u2.fq.gz" \
    ILLUMINACLIP:"$AD":2:30:10 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36 2> "$tmp/trimmomatic.log"
  grep -q "Completed successfully" "$tmp/trimmomatic.log"
  touch "$tmp/DONE"
  rm -rf "$d"; mv "$tmp" "$d"
  echo "$S $name trimmed"
done
