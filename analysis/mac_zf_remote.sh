#!/usr/bin/env bash
# 在 Mac mini 上运行：斑马鱼水样与皮肤组织 WGS 按论文流程分段比对（可续跑）。等 3 个小文库跑完再开始，最多 10 线程。
cd /Volumes/data/work/edna_zf_2612 || exit 1
E=$HOME/work/edna_remap_2610/env; export JAVA_HOME=$E/lib/jvm; export PATH=$JAVA_HOME/bin:$E/bin:/opt/homebrew/bin:$PATH ZCAT="pigz -dc" SPLIT=gsplit
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
until grep -q SMALL_DONE /Volumes/data/work/edna_remap_2610/logs/small_libs.log 2>/dev/null; do sleep 300; done
mkdir -p refs/ZF/index out tmp
if [ ! -s refs/ZF/ref.fa.fai ]; then samtools faidx ref_src/GCF_049306965.1_GRCz12tu_genomic.fna
  samtools faidx ref_src/GCF_049306965.1_GRCz12tu_genomic.fna $(cut -f1 ref_src/GCF_049306965.1_GRCz12tu_genomic.fna.fai | grep '^NC_') > refs/ZF/ref.fa.tmp && mv refs/ZF/ref.fa.tmp refs/ZF/ref.fa && samtools faidx refs/ZF/ref.fa; fi
if [ ! -e refs/ZF/index/DONE ]; then rm -f refs/ZF/index/ref.*; bowtie2-build --threads 10 refs/ZF/ref.fa refs/ZF/index/ref > refs/ZF/index/build.log 2>&1 && touch refs/ZF/index/DONE || exit 1; fi
for s in Water Skin; do [ -s out/ZF_$s/ZF_$s.mapped.bam.bai ] && continue
  TMP_DIR=$PWD/tmp/$s TRIM_THREADS=2 bash scripts/trim_map_chunked.sh ZF_$s raw/WGS_${s}_1.fq.gz raw/WGS_${s}_2.fq.gz refs/ZF out adapters/truseq3.fa 8 || exit 1; done
echo ZF_DONE
