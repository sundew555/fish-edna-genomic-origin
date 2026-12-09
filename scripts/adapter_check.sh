#!/usr/bin/env bash
# Which adapters are in the reads? Counts reads containing the start of the Illumina TruSeq and
# MGI/DNBSEQ 3' adapters in the first N reads of each FASTQ. Use the result to choose the adapter
# file for trim_and_map.sh: DNBSEQ instruments can sequence libraries built with either adapter
# type, so the platform alone does not tell.
#
# usage: adapter_check.sh [-n READS] R1.fastq.gz [R2.fastq.gz ...]   (default N = 1,000,000)
set -euo pipefail
N=1000000
while getopts "n:h" o; do case $o in n) N=$OPTARG ;; *) sed -n '2,8p' "$0"; exit 1 ;; esac; done
shift $((OPTIND - 1)); [ $# -gt 0 ] || { sed -n '2,8p' "$0"; exit 1; }
printf "file\treads\tTruSeq_R1\tTruSeq_R2\tMGI_R1\tMGI_R2\tsuggested\n"
for f in "$@"; do
  zcat -f "$f" | head -n $((4 * N)) | awk -v f="$(basename "$f")" 'NR%4==2{
    n++
    if (index($0, "AGATCGGAAGAGCACACGTC")) t1++   # TruSeq read-1 adapter
    if (index($0, "AGATCGGAAGAGCGTCGTGT")) t2++   # TruSeq read-2 adapter
    if (index($0, "AAGTCGGAGGCCAAGCGGTC")) m1++   # MGI read-1 adapter
    if (index($0, "AAGTCGGATCGTAGCCATGT")) m2++   # MGI read-2 adapter
  } END {
    t = t1 + t2; m = m1 + m2
    s = (t == 0 && m == 0) ? "none_found" : (t >= m ? "adapters/TruSeq3-PE.fa" : "adapters/MGI-PE.fa")
    printf "%s\t%d\t%d\t%d\t%d\t%d\t%s\n", f, n, t1, t2, m1, m2, s
  }'
done
