#!/usr/bin/env bash
# Stage 2, step 1 (as run): species repeat library = the families RepeatModeler found in its first four rounds
# (RepeatScout on 40 Mb, RECON on 3, 9 and 27 Mb), classified with RepeatClassifier. The fifth round was not
# used: after a restart, -recoverDir resampled it at 243 Mb instead of 81 Mb, which was estimated at 26-57 h.
# Resumable: the classified library is written as CODE-families.fa only when RepeatClassifier finishes.
# usage: run_classifier.sh CODE RM_WORK_DIR(repeatlib/CODE) THREADS
set -euo pipefail
code=$1; d=$2; t=$3
export PATH="$HOME/miniconda3/envs/repeatmod/bin:$PATH"
[ -e "$d/DONE" ] && { echo "$code done"; exit 0; }
rm_dir=$(ls -d "$d"/RM_* | tail -1)
c="$d/classify"; rm -rf "$c"; mkdir -p "$c"
cp "$rm_dir/consensi.fa" "$rm_dir/families.stk" "$c/"
cd "$c"
RepeatClassifier -consensi consensi.fa -stockholm families.stk -threads "$t" > classifier.log 2>&1
cp consensi.fa.classified "$d/$code-families.fa"
touch "$d/DONE"
echo "$code classified: $(grep -c '>' "$d/$code-families.fa") families"
