#!/usr/bin/env bash
# Trim paired-end shotgun eDNA reads and map them to a reference built by prepare_reference.sh.
#
#   Trimmomatic PE  ILLUMINACLIP:<adapters>:2:30:10 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36
#   Bowtie2 (default end-to-end) with the surviving pairs (-1/-2) and the reads whose mate was
#   dropped (-U), samtools sort, flagstat on all reads, then a BAM of the mapped reads only.
#   No MAPQ filter is applied, so reads with several equally good hits are kept once each.
#
# usage: trim_and_map.sh -s SAMPLE -1 R1.fastq.gz -2 R2.fastq.gz -r REF_DIR -o OUT_DIR
#                        [-a adapters.fa] [-t THREADS] [-x] [-d]
#   -a  adapter FASTA for Trimmomatic (default adapters/TruSeq3-PE.fa; run adapter_check.sh first)
#   -t  threads (default 8)
#   -x  reads are already trimmed: skip Trimmomatic and map R1/R2 as pairs
#   -d  delete the trimmed FASTQ files at the end
#
# outputs in OUT_DIR/SAMPLE: SAMPLE.mapped.bam(.bai), SAMPLE.flagstat, SAMPLE.bowtie2.log,
#                            SAMPLE.trimmomatic.log, clean/ (trimmed reads)
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ADAPTERS="$SCRIPT_DIR/../adapters/TruSeq3-PE.fa"
S="" R1="" R2="" REF="" OUT="" T=8 TRIM=yes CLEANUP=no
while getopts "s:1:2:r:o:a:t:xdh" o; do
  case $o in
    s) S=$OPTARG ;; 1) R1=$OPTARG ;; 2) R2=$OPTARG ;; r) REF=$OPTARG ;; o) OUT=$OPTARG ;;
    a) ADAPTERS=$OPTARG ;; t) T=$OPTARG ;; x) TRIM=no ;; d) CLEANUP=yes ;;
    *) sed -n '2,19p' "$0"; exit 1 ;;
  esac
done
[ -n "$S" ] && [ -n "$R1" ] && [ -n "$R2" ] && [ -n "$REF" ] && [ -n "$OUT" ] || { sed -n '2,19p' "$0"; exit 1; }
[ -s "$REF/index/ref.1.bt2" ] || [ -s "$REF/index/ref.1.bt2l" ] || { echo "no Bowtie2 index in $REF/index"; exit 1; }
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1

D="$OUT/$S"; C="$D/clean"; mkdir -p "$C"
if [ "$TRIM" = yes ]; then
  trimmomatic PE -threads "$T" -phred33 "$R1" "$R2" \
    "$C/$S.clean_1.fastq.gz" "$C/$S.unpaired_1.fastq.gz" "$C/$S.clean_2.fastq.gz" "$C/$S.unpaired_2.fastq.gz" \
    ILLUMINACLIP:"$ADAPTERS":2:30:10 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36 \
    2> "$D/$S.trimmomatic.log"
  grep -q "Completed successfully" "$D/$S.trimmomatic.log"
  IN=(-1 "$C/$S.clean_1.fastq.gz" -2 "$C/$S.clean_2.fastq.gz" -U "$C/$S.unpaired_1.fastq.gz,$C/$S.unpaired_2.fastq.gz")
else
  IN=(-1 "$R1" -2 "$R2")
fi

bowtie2 -p "$T" -x "$REF/index/ref" "${IN[@]}" 2> "$D/$S.bowtie2.log" \
  | samtools sort -@ 4 -m 1G -T "$D/$S.tmp" -o "$D/$S.sorted.bam" -
samtools flagstat -@ 4 "$D/$S.sorted.bam" > "$D/$S.flagstat"
samtools view -@ 4 -b -F 4 -o "$D/$S.mapped.bam" "$D/$S.sorted.bam"
samtools index "$D/$S.mapped.bam"
rm -f "$D/$S.sorted.bam"
[ "$CLEANUP" = yes ] && rm -f "$C"/*.fastq.gz
echo "$S: $(grep -m1 'overall alignment rate' "$D/$S.bowtie2.log")"
