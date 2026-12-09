#!/bin/bash
# Compute-heavy part, run on the Mac mini (Apple M-series, arm64), 10 threads:
#   bowtie2-build -> Trimmomatic 0.39 (same parameters as original) -> Bowtie2 (default end-to-end,
#   -1/-2 paired + -U unpaired_1,unpaired_2) -> samtools sort -> flagstat (full BAM) ->
#   mapped-only BAM (-F 4) + index.  Adapter k-mer counts on the clean reads.
# Layout under ROOT (mirrors $DATA_ROOT on the workstation):
#   raw/<S>.raw_{1,2}.fastq.gz  ref/<S>/chromosomes.fa  adapters/<set>.fa
# usage: mac_pipeline.sh "<S:set> <S:set> ..."   e.g. "CC:mgi CI:mgi"
set -uo pipefail
ROOT="${ROOT:-/Volumes/data/work/edna_remap_2610}"
ENV="${ENV:-$HOME/work/edna_remap_2610/env}"
T="${T:-10}"
export JAVA_HOME="$ENV/lib/jvm" PATH="$ENV/bin:$ENV/lib/jvm/bin:$PATH"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"; mkdir -p logs index clean bam adapter_check

for job in $1; do
  S=${job%%:*}; SET=${job##*:}
  echo "=== $S $SET start $(date)"
  # 1. index (once per species)
  if [ ! -s index/$S/chromosomes.1.bt2 ] && [ ! -s index/$S/chromosomes.1.bt2l ]; then
    mkdir -p index/$S
    bowtie2-build --threads $T ref/$S/chromosomes.fa index/$S/chromosomes > logs/bowtie2-build_$S.log 2>&1 \
      || { echo "bowtie2-build FAILED $S"; continue; }
    echo "index $S done $(date)"
  fi
  # 2. trimming
  C=clean/$SET; mkdir -p $C
  if [ ! -s logs/${S}_${SET}.trimmomatic.log ] || ! grep -q "Completed successfully" logs/${S}_${SET}.trimmomatic.log; then
    trimmomatic PE -threads $T -phred33 raw/$S.raw_1.fastq.gz raw/$S.raw_2.fastq.gz \
      $C/$S.clean_1.fastq.gz $C/$S.unpaired_1.fastq.gz $C/$S.clean_2.fastq.gz $C/$S.unpaired_2.fastq.gz \
      ILLUMINACLIP:adapters/$SET.fa:2:30:10 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36 \
      2> logs/${S}_${SET}.trimmomatic.log || { echo "trimmomatic FAILED $S $SET"; continue; }
    echo "trim $S $SET done $(date)"
  fi
  # adapter k-mer counts on clean reads (background, single thread each)
  ( for f in $C/$S.clean_1.fastq.gz $C/$S.clean_2.fastq.gz $C/$S.unpaired_1.fastq.gz $C/$S.unpaired_2.fastq.gz; do
      bash "$SCRIPT_DIR/adapter_count.sh" $f; done > adapter_check/${S}_${SET}_clean_counts.tsv ) &
  # 3. mapping -> sorted full BAM -> flagstat -> mapped-only BAM
  B=bam/$SET; mkdir -p $B
  if [ ! -s $B/${S}.mapped.sorted.bam.bai ]; then
    bowtie2 -p $((T-1)) -x index/$S/chromosomes \
      -1 $C/$S.clean_1.fastq.gz -2 $C/$S.clean_2.fastq.gz \
      -U $C/$S.unpaired_1.fastq.gz,$C/$S.unpaired_2.fastq.gz \
      2> $B/${S}.bowtie2.log \
    | samtools sort -@ 4 -m 1G -T $B/${S}.tmp -o $B/${S}.sorted.bam - \
      || { echo "mapping FAILED $S $SET"; continue; }
    samtools flagstat -@ 4 $B/${S}.sorted.bam > $B/${S}.flagstat
    samtools view -@ 4 -b -F 4 -o $B/${S}.mapped.sorted.bam $B/${S}.sorted.bam
    samtools index $B/${S}.mapped.sorted.bam
    rm -f $B/${S}.sorted.bam
    echo "map $S $SET done $(date)"
  fi
  wait
  touch $B/${S}.DONE
done
echo "ALL DONE $(date)"
