#!/usr/bin/env bash
# 在 Mac mini 上运行（可续跑）：把公共养殖水样的整个 run 下载下来，比到对应鱼种的"rDNA 单元 + 线粒体"小参考，比完删原始文件。
# 清单 pub_deep_runs.tsv：run、鱼种标签（逗号分隔，可多个）、ENA 的 fastq 路径（分号分隔）。每个 run × 鱼种一个 BAM，已有的跳过。
# 用法：nohup bash mac_pub_deep.sh > deep.log 2>&1 &    重跑同一命令即续跑（下载用 curl -C - 断点续传）。
E=$HOME/work/edna_remap_2610/env; export PATH=$E/bin:/opt/homebrew/bin:$PATH
W=/Volumes/data/work/edna_post_2612/pub_deep; cd $W; mkdir -p raw out
for sp in $(cut -f2 pub_deep_runs.tsv | tr ',' '\n' | sort -u); do [ -s mini/$sp/mini.1.bt2 ] || bowtie2-build -q mini/$sp/mini.fa mini/$sp/mini > /dev/null; done
# 16 连接分段下载（国际线路单连接只有约 0.5 MB/s）：每段各自断点续传，全部到齐、大小核对无误后再拼接
pget() { url=$1 out=$2; size=$(curl -sI -L "$url" | awk 'tolower($1)=="content-length:"{s=$2} END{print s+0}' | tr -d '\r'); [ "$size" -gt 0 ] || return 1
  N=16; step=$(( (size + N - 1) / N )); pids=""
  for i in $(seq 0 $((N-1))); do a=$((i*step)); b=$((a+step-1)); [ $b -ge $size ] && b=$((size-1)); [ $a -gt $b ] && continue; want=$((b-a+1)); p=$out.p$i
    ( n=0; while :; do have=$(stat -f %z $p 2> /dev/null || echo 0); [ $have -ge $want ] && break; curl -sS -f -r $((a+have))-$b "$url" >> $p 2> /dev/null; n=$((n+1)); [ $n -ge 300 ] && exit 1; sleep 3; done ) & pids="$pids $!"
  done
  for q in $pids; do wait $q || return 1; done
  cat $(for i in $(seq 0 $((N-1))); do [ -e $out.p$i ] && echo $out.p$i; done) > $out.tmp && [ "$(stat -f %z $out.tmp)" = "$size" ] && mv $out.tmp $out && rm -f $out.p*; }
one() { r=$1 sps=$2 urls=$3; need=0; for sp in ${sps//,/ }; do [ -s out/$sp.$r.bam ] || need=1; done; [ $need = 0 ] && return 0
  fs=""; for u in ${urls//;/ }; do f=raw/$(basename $u); fs="$fs,$f"
    [ -e $f.ok ] || { pget "https://$u" $f && gzip -t $f 2> /dev/null && touch $f.ok || { echo "$r $f 下载或校验失败"; rm -f $f; return 1; }; }
  done
  for sp in ${sps//,/ }; do [ -s out/$sp.$r.bam ] && continue
    bowtie2 -p 3 --no-unal -x mini/$sp/mini -U ${fs#,} 2> out/$sp.$r.bowtie2.log | samtools sort -m 1G -o out/$sp.$r.bam.tmp - && mv out/$sp.$r.bam.tmp out/$sp.$r.bam
  done
  ok=1; for sp in ${sps//,/ }; do [ -s out/$sp.$r.bam ] || ok=0; done; [ $ok = 1 ] && for u in ${urls//;/ }; do rm -f raw/$(basename $u) raw/$(basename $u).ok; done
  echo "$(date '+%F %T') $r done"; }
export -f one pget
for pass in 1 2 3; do awk -F'\t' '{print $1" "$2" "$3}' pub_deep_runs.tsv | xargs -P 2 -L 1 bash -c 'one $0 $1 $2'; done
echo "DEEP_DONE $(date)"
