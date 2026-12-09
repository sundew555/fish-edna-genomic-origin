#!/usr/bin/env bash
# 在 Mac mini 上运行（可续跑）：斑马鱼水样与皮肤组织的已比对 reads 重新比到"两种 45S rDNA 单元 + 线粒体"小参考，输出逐碱基深度。
E=$HOME/work/edna_remap_2610/env; export PATH=$E/bin:/opt/homebrew/bin:$PATH
W=/Volumes/data/work/edna_post_2612/rdna_ZF; Z=/Volumes/data/work/edna_zf_2612; cd $W
[ -s mini.1.bt2 ] || bowtie2-build -q mini.fa mini > /dev/null
for s in Water Skin; do [ -s $s.depth.tsv ] && continue
  samtools fastq -@ 2 $Z/out/ZF_$s/ZF_$s.mapped.bam 2>/dev/null | bowtie2 -p 8 --no-unal -x mini -U - 2> $s.bowtie2.log | samtools sort -m 1G -o $s.mini.bam - && samtools depth -a $s.mini.bam > $s.depth.tsv.tmp && mv $s.depth.tsv.tmp $s.depth.tsv
done; echo "ZF_RDNA_DONE $(date)"
