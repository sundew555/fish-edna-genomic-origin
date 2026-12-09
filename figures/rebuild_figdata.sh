#!/usr/bin/env bash
# Rebuild the intermediate tables behind Figures 4c and 5 (per-alignment tables, mitogenome-only
# alignments, per-gene counts, down-sampling metrics) from the mapped-read BAMs of the December 2026
# re-run (same reads and pipeline as the paper). The original intermediate tables are no longer available.
# GC (gibel carp library on the gibel carp assembly) and ZF (zebrafish tank water) were added later; their
# down-sampling metrics are computed in a second run (depth_extra/) and appended to those of the five species.
# Resumable: every product is written to .tmp and renamed; finished steps are skipped.
# usage: rebuild_figdata.sh            (env: DATA_ROOT, default ~/work/edna_revision_2612; T threads, default 20)
set -euo pipefail
HERE="$(cd "$(dirname "$(realpath "$0")")" && pwd)"
REPO="$HERE/.."; SC="$REPO/scripts"; [ -e "$SC/bam_to_reads.py" ] || SC="$HERE"
R="${DATA_ROOT:-$HOME/work/edna_revision_2612}"; F="$R/figdata"; T="${T:-20}"
export PATH="$HOME/miniconda3/envs/edna_remap/bin:$PATH"
mkdir -p "$F/refs" "$F/reads_npz" "$F/mito" "$F/gb" "$F/depth"
declare -A BAM=( [CC]="$R/bam/small/CC.mapped.sorted.bam" [CI]="$R/bam/small/CI.mapped.sorted.bam" [MP]="$R/bam/small/MP.mapped.sorted.bam"
                 [JY]="$R/bam/JY/JY.mapped.bam" [PP]="$R/bam/PP/PP.mapped.bam"
                 [GC]="$R/bam/GC60/GC60.mapped.bam" [ZF]="$R/bam/ZF/ZF_Water/ZF_Water.mapped.bam" )
declare -A MT=( [CC]=NC_001606.1 [CI]=NC_010288.1 [MP]=NC_011141.1 [JY]=NC_002079.1 [PP]=MW007386.1 [GC]=NC_014177.1 [ZF]=NC_002333.2 )
declare -A CLEAN=( [CC]=40259363 [CI]=44409572 [MP]=44209533 [JY]=512174023 [PP]=592096005 [GC]=608195575 [ZF]=806007654 )
log() { echo "[$(date '+%F %T')] $*"; }

SPECS=(); EXTRA=()
for S in CC CI MP JY PP GC ZF; do
  REF="$F/refs/$S"; M="$F/mito/$S"; mkdir -p "$REF" "$M"
  # 1. reference tables (bins of every sequence in the BAM header; labels and types from the published bin counts)
  if [ ! -s "$REF/seq_info.tsv" ]; then
    python3 "$HERE/figdata_ref.py" "${BAM[$S]}" "$REPO/paper/bin_counts/$S.bin_counts_1kb.tsv.gz" "$REF"
  fi
  # 2. GenBank record and FASTA of the mitogenome
  for fmt in gb fasta; do
    [ -s "$F/gb/${MT[$S]}.$fmt" ] || { curl -fsS --retry 5 "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=${MT[$S]}&rettype=$fmt&retmode=text" -o "$F/gb/${MT[$S]}.$fmt.tmp" && mv "$F/gb/${MT[$S]}.$fmt.tmp" "$F/gb/${MT[$S]}.$fmt"; sleep 1; }
  done
  # 3. per-alignment table of the whole-genome alignment
  if [ ! -s "$F/reads_npz/$S.npz" ]; then
    log "$S bam_to_reads"; python3 "$SC/bam_to_reads.py" "${BAM[$S]}" "$REF" "$F/reads_npz/$S.tmp.npz" && mv "$F/reads_npz/$S.tmp.npz" "$F/reads_npz/$S.npz"
  fi
  # 4. mitogenome-only alignment of all mapped reads, as single-end reads (Bowtie2 --sensitive)
  if [ ! -s "$M/$S.mito.bam.bai" ]; then
    log "$S mito alignment"
    awk '/^>/{print $1; next}{print}' "$F/gb/${MT[$S]}.fasta" > "$M/mito.fa"; bowtie2-build -q "$M/mito.fa" "$M/mito" > /dev/null
    samtools fastq -n -@ 4 "${BAM[$S]}" 2> /dev/null | bowtie2 -p "$T" -x "$M/mito" --no-unal --sensitive -U - 2> "$M/$S.mito.bowtie2.log" \
      | samtools sort -@ 4 -m 1G -o "$M/$S.mito.tmp.bam" - && mv "$M/$S.mito.tmp.bam" "$M/$S.mito.bam" && samtools index "$M/$S.mito.bam"
  fi
  if [ ! -s "$F/reads_npz/$S.mito.npz" ]; then
    mkdir -p "$M/ref"; L=$(awk '!/^>/{n+=length($0)} END{print n}' "$M/mito.fa"); ID=$(sed -n '1s/^>//p' "$M/mito.fa")
    awk -v id="$ID" -v L="$L" 'BEGIN{for(s=0;s<L;s+=1000){e=s+1000; if(e>L)e=L; print id"\t"s"\t"e}}' > "$M/ref/bins.bed"; echo 1000 > "$M/ref/bin_size.txt"
    printf 'id\tlabel\ttype\tlength\n%s\tMT\tmito\t%s\n' "$ID" "$L" > "$M/ref/seq_info.tsv"
    python3 "$SC/bam_to_reads.py" "$M/$S.mito.bam" "$M/ref" "$F/reads_npz/$S.mito.tmp.npz" && mv "$F/reads_npz/$S.mito.tmp.npz" "$F/reads_npz/$S.mito.npz"
  fi
  # 5. per-gene counts on the mitogenome-only alignment
  [ -s "$F/mito/$S.tsv" ] || { python3 "$SC/mito_genes.py" --bam "$M/$S.mito.bam" --genbank "$F/gb/${MT[$S]}.gb" -o "$F/mito/$S.tmp.tsv" && mv "$F/mito/$S.tmp.tsv" "$F/mito/$S.tsv"; }
  spec="$S:$F/reads_npz/$S.npz:$REF:${CLEAN[$S]}:$F/gb/${MT[$S]}.gb:$F/reads_npz/$S.mito.npz"
  case $S in GC|ZF) EXTRA+=("$spec") ;; *) SPECS+=("$spec") ;; esac
  log "$S done"
done
# 6. down-sampling metrics (five draws per depth)
if [ ! -e "$F/depth/DONE" ]; then
  log "depth metrics"; python3 "$SC/depth_metrics.py" -o "$F/depth" --reps 5 "${SPECS[@]}" && touch "$F/depth/DONE"
fi
if [ ! -e "$F/depth_extra/DONE" ]; then
  log "depth metrics (GC, ZF)"; python3 "$SC/depth_metrics.py" -o "$F/depth_extra" --reps 5 "${EXTRA[@]}" && touch "$F/depth_extra/DONE"
fi
mkdir -p "$F/depth7"                                   # the seven libraries in one table
for f in depth_metrics_all.tsv depth_metrics_summary.tsv depth_mito_genes.tsv; do
  { cat "$F/depth/$f"; tail -n +2 "$F/depth_extra/$f"; } > "$F/depth7/$f"
done
log "FIGDATA_DONE"
