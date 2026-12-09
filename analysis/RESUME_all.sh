#!/usr/bin/env bash
# 一键续跑：开机后执行本脚本即可，所有步骤都会跳过已完成的部分、只重做被中断的部分。
#   参考基因组与 Bowtie2 索引（半成品索引会删掉重建）→ 鲤鱼 60 Gb 文库分段比对（已完成的段跳过）
#   → Mac mini 上 3 个小文库（Mac 不关机，远端任务不受本机关机影响；本机只负责传文件和拉回结果）。
# 已在运行的步骤不会重复启动。日志都在 $DATA_ROOT/logs/。
D="$(cd "$(dirname "$0")" && pwd)"; source "$D/config.sh"; L="$DATA_ROOT/logs"; mkdir -p "$L"
start() { name=$1; shift; if pgrep -f "$(basename "$1")" > /dev/null; then echo "$name 已在运行"; else nohup "$@" >> "$L/$name.log" 2>&1 & echo "$name 已启动"; fi; }
for s in CC CI MP; do i="$DATA_ROOT/index/$s/chromosomes"      # 半成品索引：有文件但缺最后一个 → 删掉重建
  if ls "$i".*.bt2* > /dev/null 2>&1 && [ ! -s "$i.rev.2.bt2" ] && ! pgrep -f "bowtie2-build.*index/$s/" > /dev/null; then rm -f "$i".*.bt2*; echo "删除未完成的 $s 索引"; fi
done
start refs "$D/00_refs.sh"
start cc60_bowtie2 "$D/10_local_cc60_bowtie2.sh"
grep -q "MAC SMALL LIBS DONE" "$L/mac_small_libs.log" 2>/dev/null || start mac_small_libs "$D/11_mac_small_libs.sh"
grep -q "MAC ZEBRAFISH DONE" "$L/mac_zebrafish.log" 2>/dev/null || start mac_zebrafish "$D/12_mac_zebrafish.sh"
grep -q "KRAKEN DONE" "$L/kraken.log" 2>/dev/null || start kraken "$D/06_kraken_subsample.sh"
grep -q "CRUCIAN QUEUE DONE" "$L/crucian.log" 2>/dev/null || start crucian "$D/13_local_crucian.sh"
grep -q "PP QUEUE DONE" "$L/pp.log" 2>/dev/null || start pp "$D/14_local_pp.sh"
grep -q "MAC PUBLIC DONE" "$L/mac_public.log" 2>/dev/null || start mac_public "$D/15_mac_public_salmon.sh"
grep -q "COMPETITIVE DONE" "$L/competitive.log" 2>/dev/null || start competitive "$D/16_competitive.sh"
grep -q "GC60 OWN GENOME DONE" "$L/gc60_own.log" 2>/dev/null || start gc60_own "$D/29_gibel_own_genome.sh"   # 需要环境变量 MAC=user@host
