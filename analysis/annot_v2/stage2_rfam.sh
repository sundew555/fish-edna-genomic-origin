#!/usr/bin/env bash
# Stage 2: Rfam (Infernal cmscan, Rfam-recommended settings: gathering thresholds, clan competition) on the
# stage 1 locus sequences. Resumable: output written to .tmp and renamed; existing output is skipped.
# usage: stage2_rfam.sh LOCI.fa RFAM_DIR OUT.tblout THREADS
set -euo pipefail
fa=$1 rf=$2 out=$3 t=$4
[ -s "$out" ] && { echo "$out exists"; exit 0; }
E=$HOME/miniconda3/envs/genannot/bin
Z=$(awk -v n="$(grep -v '>' "$fa" | tr -d '\n' | wc -c)" 'BEGIN{printf "%.6f", n*2/1e6}')
"$E/cmscan" --cpu "$t" -Z "$Z" --cut_ga --rfam --nohmmonly --fmt 2 --clanin "$rf/Rfam.clanin" --oclan \
  --tblout "$out.tmp" "$rf/Rfam.cm" "$fa" > "$out.log.tmp"
mv "$out.log.tmp" "$out.log"; mv "$out.tmp" "$out"
