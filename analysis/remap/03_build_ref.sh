#!/bin/bash
# Step 3: rebuild the exact chromosome+mitogenome reference used in the original analysis
# (sequence set and order = the original chromosome_list.txt of each species), 1-kb bin BED,
# and (optionally) the Bowtie2 index.
# usage: 03_build_ref.sh <SAMPLE> [build_index:yes|no] [threads]
set -euo pipefail
source "$(dirname "$0")/config.sh"; activate_env
S=$1; BUILD=${2:-yes}; T=${3:-8}
RAW="$DATA_ROOT/ref/raw"; OUT="$DATA_ROOT/ref/$S"; mkdir -p "$OUT" "$DATA_ROOT/index/$S"

case $S in
  CC) GENOME=GCF_018340385.1_ASM1834038v1_genomic.fna.gz; MT=NC_001606.1
      LIST="$OLD_DIR/鲤鱼/01热图绘制（1kb）/01各个Bin_Reads数统计/chromosome_list.txt" ;;
  CI) GENOME=GCF_019924925.1_HZGC01_genomic.fna.gz;       MT=NC_010288.1
      LIST="$OLD_DIR/草鱼/01热图绘制（1kb）/01各个Bin_Reads数统计/chromosome_list.txt" ;;
  MP) GENOME=GCA_049864055.1_ASM4986405v1_genomic.fna.gz; MT=NC_011141.1
      LIST="$OLD_DIR/青鱼/01热图绘制（1kb）/01各个Bin_Reads数统计/chromosome_list.txt" ;;
esac
tr -d '\r' < "$LIST" | grep -v '^$' > "$OUT/chromosome_list.txt"

# genome + RefSeq mitogenome (mito only added if not already in the assembly)
if [ ! -s "$OUT/all.fa" ]; then
  zcat "$RAW/$GENOME" > "$OUT/all.fa"
  grep -q "^>$MT" "$OUT/all.fa" || cat "$RAW/$MT.fasta" >> "$OUT/all.fa"
  samtools faidx "$OUT/all.fa"
fi
# extract in original order (samtools faidx writes header = ID only, as in the original)
samtools faidx "$OUT/all.fa" -r "$OUT/chromosome_list.txt" > "$OUT/chromosomes.fa"
samtools faidx "$OUT/chromosomes.fa"
rm -f "$OUT/all.fa" "$OUT/all.fa.fai"
n_list=$(wc -l < "$OUT/chromosome_list.txt"); n_fa=$(wc -l < "$OUT/chromosomes.fa.fai")
echo "$S: $n_fa / $n_list sequences extracted"; [ "$n_list" = "$n_fa" ]

# 1-kb bins: [0,1000),[1000,2000)... last bin truncated at the sequence end (same as original python)
awk 'BEGIN{OFS="\t"}{for(s=0;s<$2;s+=1000){e=s+1000; if(e>$2)e=$2; print $1,s,e}}' \
    "$OUT/chromosomes.fa.fai" > "$OUT/bins_1kb.bed"
echo "$S: $(wc -l < "$OUT/bins_1kb.bed") 1-kb bins"

if [ "$BUILD" = yes ] && [ ! -s "$DATA_ROOT/index/$S/chromosomes.1.bt2" ]; then
  bowtie2-build --threads "$T" "$OUT/chromosomes.fa" "$DATA_ROOT/index/$S/chromosomes" \
      > "$DATA_ROOT/logs/bowtie2-build_$S.log" 2>&1
fi
