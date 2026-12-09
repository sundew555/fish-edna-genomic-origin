#!/usr/bin/env bash
# 在 Mac mini 上运行（可续跑，每个 run 一个完成标记）：大西洋鲑养殖水 15 个 run 的原始 reads 比到
# "45S rDNA 单元 + 线粒体基因组 + 读数最高的那个核窗口"小参考。染色体参考里没有线粒体，所以线粒体必须这样单独定量。
E=$HOME/work/edna_remap_2610/env; export PATH=$E/bin:/opt/homebrew/bin:$PATH
W=/Volumes/data/work/edna_post_2612/rdna_SS; R=/Volumes/data/work/edna_public_2612; cd $W
until grep -q ZF_RDNA_DONE ../rdna_ZF/rdna.log 2>/dev/null; do sleep 60; done
[ -s mini.1.bt2 ] || bowtie2-build -q mini.fa mini > /dev/null
for r in $(cat $R/runs.txt); do [ -s $r.bam ] && continue
  bowtie2 -p 10 --no-unal -x mini -U $R/raw/${r}_1.fastq.gz,$R/raw/${r}_2.fastq.gz 2> $r.bowtie2.log | samtools sort -m 1G -o $r.bam.tmp - && mv $r.bam.tmp $r.bam
done
samtools merge -f pooled.bam SRR*.bam && samtools depth -a pooled.bam > pooled.depth.tsv
for r in $(cat $R/runs.txt); do samtools index $r.bam; echo "$r $(samtools idxstats $r.bam | cut -f1,3 | tr '\n\t' ' :')"; done > per_run_counts.txt
echo "PUB_RDNA_DONE $(date)"
