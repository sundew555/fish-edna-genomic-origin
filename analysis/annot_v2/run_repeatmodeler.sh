#!/usr/bin/env bash
# Stage 2, step 1: species-specific repeat library with RepeatModeler 2 (-quick: sample sizes before 2.0.4,
# 243 Mb in 6 rounds; the high-copy families that make up the peaks are found in the first rounds).
# Resumable: rerunning the same command continues an interrupted run with -recoverDir; DONE marks completion.
# usage: run_repeatmodeler.sh CODE GENOME.fa OUT_DIR THREADS [ENV_BIN]
set -euo pipefail
code=$1; genome=$2; out=$3; threads=$4
bin=${5:-$HOME/miniconda3/envs/repeatmod/bin}
export PATH="$bin:$PATH"
mkdir -p "$out"; cd "$out"
[ -e DONE ] && { echo "$code already done"; exit 0; }
if [ ! -e db.DONE ]; then
  BuildDatabase -name "$code" "$genome" > builddb.log 2>&1
  touch db.DONE
fi
prev=$(ls -d RM_* 2>/dev/null | tail -1 || true)
if [ -n "$prev" ] && [ ! -e "$code-families.fa" ]; then
  RepeatModeler -database "$code" -threads "$threads" -quick -srand 1 -recoverDir "$prev" >> rmod.log 2>&1
else
  RepeatModeler -database "$code" -threads "$threads" -quick -srand 1 >> rmod.log 2>&1
fi
[ -s "$code-families.fa" ] && touch DONE
