#!/usr/bin/env bash
# 在 Mac mini 上运行（本机关机期间的收尾，可续跑）：
#  a) 鳑鲏 45S rDNA 单元定量（一个 1300 万对的原始切段比到"rDNA 单元 + 线粒体"）；
#  b) 斑马鱼水样、皮肤组织比对完成后，按 MAPQ 三档统计 1 kb 窗口读数，并清掉切段和临时文件；
#  c) 公共数据（大西洋鲑养殖水）比对完成后，同样统计窗口读数。
# 结果留在 /Volumes/data/work/edna_post_2612/，本机开机后拉回分析。
E=$HOME/work/edna_remap_2610/env; export PATH=$E/bin:/opt/homebrew/bin:$PATH
W=/Volumes/data/work/edna_post_2612; mkdir -p $W/bins $W/rdna_PP; cd $W
bins() { BAM=$1 OUT=$2; mkdir -p $OUT; [ -e $OUT/DONE ] && return 0
  one() { c=$1; [ -s "$OUT/$c.tsv" ] && return 0
    samtools view -F 0x904 "$BAM" "$c" | awk -v c="$c" 'BEGIN{OFS="\t"} {lo=int(($4-1)/1000); hi=int(($4+length($10)-2)/1000); q=$5; a[lo]++; if(q>=1)b[lo]++; if(q>=30)d[lo]++; if(hi>lo){a[hi]++; if(q>=1)b[hi]++; if(q>=30)d[hi]++}; if(lo>m)m=lo; if(hi>m)m=hi} END{for(i=0;i<=m;i++) if(a[i]) print c,i*1000,a[i],b[i]+0,d[i]+0}' > "$OUT/$c.tsv.tmp" && mv "$OUT/$c.tsv.tmp" "$OUT/$c.tsv"; }
  export -f one; export BAM OUT; samtools idxstats "$BAM" | awk '$3>0{print $1}' | xargs -P 3 -I{} bash -c 'one {}'; touch $OUT/DONE; }
if [ ! -s rdna_PP/depth.tsv ]; then bowtie2-build -q rdna_PP/mini.fa rdna_PP/mini > /dev/null
  bowtie2 -p 2 --no-unal -x rdna_PP/mini -U rdna_PP/r1_005.fq.gz,rdna_PP/r2_005.fq.gz 2> rdna_PP/bowtie2.log | samtools sort -m 1G -o rdna_PP/mini.bam - && samtools depth -a rdna_PP/mini.bam > rdna_PP/depth.tsv.tmp && mv rdna_PP/depth.tsv.tmp rdna_PP/depth.tsv; fi
echo "PP rDNA done $(date)"
Z=/Volumes/data/work/edna_zf_2612; until grep -q ZF_DONE $Z/logs/zf.log 2>/dev/null; do sleep 300; done
for s in Water Skin; do bins $Z/out/ZF_$s/ZF_$s.mapped.bam bins/ZF_$s; rm -rf $Z/out/ZF_$s/split $Z/tmp/$s; done; cp $Z/refs/ZF/ref.fa.fai bins/ZF.fai; cp $Z/out/ZF_*/ZF_*.flagstat bins/ 2>/dev/null
echo "ZF bins done $(date)"
R=/Volumes/data/work/edna_public_2612; until grep -q PUBLIC_DONE $R/logs/public.log 2>/dev/null; do sleep 300; done
for b in $R/out/*/*.mapped.bam; do r=$(basename $b .mapped.bam); bins $b bins/pub_$r; cp $R/out/$r/$r.flagstat bins/ 2>/dev/null; done; cp $R/refs/SS/ref.fa.fai bins/SS.fai
echo "POST_DONE $(date)"
