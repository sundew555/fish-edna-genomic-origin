#!/usr/bin/env bash
# Stages 2-4 after the species repeat libraries exist (repeatlib/<sp>/DONE): one chain, resumable (each step
# skips what it already finished). Waits for the libraries first.
#   stage 2  stage2_annotation.py per species
#   stage 3  stage3_features.py build / map / summary per species
#   stage 4  stage4_annotate.py for JY, PP, CC
# usage: run_stages.sh   (paths are relative to this script and to ~/work/edna_revision_2612)
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
W=$HOME/work/edna_revision_2612; A=$W/annot_v2
# bin annotation and bin counts: working copy layout first, then the repository layout (analysis/annot_v2)
FIG="$HERE/../../figures/above_mito_function.tsv"; [ -e "$FIG" ] || FIG="$HERE/../../results/above_mito_function.tsv"
BINS="$HERE/../../../fish-edna-genomic-origin/paper/bin_counts"; [ -d "$BINS" ] || BINS="$HERE/../../paper/bin_counts"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
log() { echo "[$(date '+%F %T')] $*"; }
declare -A REF=([CC]=$W/ref/CC/chromosomes.fa [CI]=$W/ref/CI/chromosomes.fa [MP]=$W/ref/MP/chromosomes.fa
                [JY]=$W/refs/JY/ref.fa [PP]=$W/refs/PP/ref.fa)
declare -A GBAM=([CC]=$W/bam/small/CC.mapped.sorted.bam [CI]=$W/bam/small/CI.mapped.sorted.bam
                 [MP]=$W/bam/small/MP.mapped.sorted.bam [JY]=$W/bam/JY/chunks/000.mapped.bam [PP]=$W/bam/PP/chunks/000.mapped.bam)
# share of read pairs used in stage 3 (JY, PP: chunks 000-003 of the split raw reads)
declare -A USED=([CC]=1 [CI]=1 [MP]=1 [JY]=0.19721 [PP]=0.16758)
# reads aligned to the fish reference in the same chunks (stage 4 comparison)
declare -A FISH=([CC]=4836175 [JY]=59235621 [PP]=78949241)

until [ -e $A/repeatlib/CC/DONE ] && [ -e $A/repeatlib/CI/DONE ] && [ -e $A/repeatlib/MP/DONE ] && \
      [ -e $A/repeatlib/JY/DONE ] && [ -e $A/repeatlib/PP/DONE ]; do sleep 120; done
log "libraries ready"

for c in CI MP PP JY CC; do
  if [ ! -s $A/stage2/$c/summary.tsv ]; then
    log "stage 2 $c"
    python3 "$HERE/stage2_annotation.py" $c $A/peaks/$c $A/repeatlib/$c/$c-families.fa $A/stage2/rdna45_full_units.fa "$FIG" $A/stage2 8 \
      > $A/logs/stage2_$c.log 2>&1
  fi
done
log "stage 2 done"

until [ -e $A/stage3/clean/PP/c003/DONE ]; do sleep 120; done
for c in CI MP PP JY CC; do
  log "stage 3 $c"
  python3 "$HERE/stage3_features.py" build $c ${REF[$c]} $BINS/$c.bin_counts_1kb.tsv.gz $A/stage2 $A/peaks/$c \
    $A/stage2/rdna45_full_units.fa $A/repeatlib/$c/$c-families.fa $A/stage3 >> $A/logs/stage3_$c.log 2>&1
  python3 "$HERE/stage3_features.py" map $c $A/stage3/clean $A/stage3 20 >> $A/logs/stage3_$c.log 2>&1
  [ -s $A/stage3/$c/summary.tsv ] || python3 "$HERE/stage3_features.py" summary $c $A/stage3 $A/stage2 $A/peaks/$c ${GBAM[$c]} ${USED[$c]} \
    >> $A/logs/stage3_$c.log 2>&1
done
log "stage 3 done"

for c in JY PP CC; do
  log "stage 4 $c"
  [ -s $A/stage4/$c/replicate_check.tsv ] || python3 "$HERE/stage4_annotate.py" $c $A/stage4 $A/stage3 ${FISH[$c]} 16 \
    > $A/logs/stage4_annot_$c.log 2>&1
done
log "all stages done"
touch $A/STAGES.DONE
