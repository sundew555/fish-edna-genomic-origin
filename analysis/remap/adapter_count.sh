#!/bin/bash
# Count reads containing adapter k-mers in a fastq(.gz). Output: one TSV line.
# MGI_F16/MGI_R16 = first 16 nt of the MGI read-1/read-2 3' adapters;
# MGI_*_full = complete adapter sequence.
# ILMN_R1/ILMN_R2 = first 20 nt of Illumina TruSeq read-1/read-2 adapters; ILMN13 = common 13-mer.
f=$1
zcat -f "$f" | awk -v f="$(basename "$f")" 'NR%4==2{
  n++;
  if(index($0,"AAGTCGGAGGCCAAGC"))a++;
  if(index($0,"AAGTCGGATCGTAGCC"))b++;
  if(index($0,"AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA"))a2++;
  if(index($0,"AAGTCGGATCGTAGCCATGTCGTTCTGTGAGCCAAGGAGTTG"))b2++;
  if(index($0,"AGATCGGAAGAGCACACGTC"))c++;
  if(index($0,"AGATCGGAAGAGCGTCGTGT"))d++;
  if(index($0,"AGATCGGAAGAGC"))e++;
}END{printf "%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\n",f,n,a,b,a2,b2,c,d,e}'
