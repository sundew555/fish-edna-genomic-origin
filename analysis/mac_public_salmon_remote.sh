#!/usr/bin/env bash
# 在 Mac mini 上运行（可续跑）：公共数据验证。PRJNA1233203（挪威卑尔根大西洋鲑循环水养殖系统的水体鸟枪法宏基因组，15 个 run）。
# 1) 从 ENA 断点续传下载 fastq（8 路并行）；2) 等斑马鱼任务结束；3) 大西洋鲑参考（Ssal_v3.1 染色体 + 线粒体）建索引；
# 4) 每个 run 按论文流程分段比对。最多 10 线程。
cd /Volumes/data/work/edna_public_2612 || exit 1
E=$HOME/work/edna_remap_2610/env; export JAVA_HOME=$E/lib/jvm; export PATH=$JAVA_HOME/bin:$E/bin:/opt/homebrew/bin:$PATH ZCAT="pigz -dc" SPLIT=gsplit
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
mkdir -p raw refs/SS/index out tmp ref_src
dl() { r=$1; for k in 1 2; do f=raw/${r}_$k.fastq.gz; [ -e $f.ok ] && continue
    for try in 1 2 3 4 5 6 7 8; do curl -fsS -C - --retry 5 --retry-delay 20 -o $f "https://ftp.sra.ebi.ac.uk/vol1/fastq/${r:0:6}/0${r: -2}/$r/${r}_$k.fastq.gz"; pigz -t $f 2>/dev/null && { touch $f.ok; break; }; sleep 30; done; done; }
export -f dl; cut -f1 runs.txt | xargs -P 4 -I{} bash -c 'dl {}'
G=GCF_905237065.1_Ssal_v3.1; [ -s ref_src/$G.fna.gz.ok ] || { curl -fsS -C - --retry 8 -o ref_src/$G.fna.gz "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/905/237/065/$G/${G}_genomic.fna.gz" && pigz -t ref_src/$G.fna.gz && touch ref_src/$G.fna.gz.ok; } || exit 1
until grep -q ZF_DONE /Volumes/data/work/edna_zf_2612/logs/zf.log 2>/dev/null; do sleep 300; done
if [ ! -s refs/SS/ref.fa.fai ]; then pigz -dc ref_src/$G.fna.gz > ref_src/all.fa && samtools faidx ref_src/all.fa
  samtools faidx ref_src/all.fa $(cut -f1 ref_src/all.fa.fai | grep '^NC_') | sed 's/ .*//' > refs/SS/ref.fa.tmp && mv refs/SS/ref.fa.tmp refs/SS/ref.fa && samtools faidx refs/SS/ref.fa && rm -f ref_src/all.fa ref_src/all.fa.fai; fi
if [ ! -e refs/SS/index/DONE ]; then rm -f refs/SS/index/ref.*; bowtie2-build --threads 10 refs/SS/ref.fa refs/SS/index/ref > refs/SS/index/build.log 2>&1 && touch refs/SS/index/DONE || exit 1; fi
for r in $(cut -f1 runs.txt); do [ -s out/$r/$r.mapped.bam.bai ] && continue; [ -e raw/${r}_1.fastq.gz.ok ] && [ -e raw/${r}_2.fastq.gz.ok ] || { echo "skip $r (download incomplete)"; continue; }
  TMP_DIR=$PWD/tmp/$r TRIM_THREADS=2 bash scripts/trim_map_chunked.sh $r raw/${r}_1.fastq.gz raw/${r}_2.fastq.gz refs/SS out adapters/truseq3.fa 8 || exit 1
  rm -rf out/$r/split tmp/$r; done
echo PUBLIC_DONE
