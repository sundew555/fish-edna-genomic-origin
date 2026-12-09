#!/usr/bin/env bash
# 本机驱动：把斑马鱼水样、皮肤组织 WGS 和 GRCz12tu 参考传到 Mac mini，远端后台比对，跑完拉回 mapped BAM 并分 MAPQ 统计窗口读数。可重跑。
set -euo pipefail
source "$(dirname "$0")/config.sh"
MAC=${MAC:?set MAC=user@host of the remote worker}; R=/Volumes/data/work/edna_zf_2612
ssh $MAC "mkdir -p $R/raw $R/ref_src $R/scripts $R/adapters $R/logs"
rsync -a "$SCRIPT_DIR/mac_zf_remote.sh" "$PROJ_DIR/scripts/trim_map_chunked.sh" $MAC:$R/scripts/
rsync -a "$PROJ_DIR/adapters/TruSeq3-PE.fa" $MAC:$R/adapters/truseq3.fa
rsync -a --partial "$ZF_DIR/斑马鱼251231-水样/分析流程-2604/reference_grcz12tu/GCF_049306965.1_GRCz12tu_genomic.fna" $MAC:$R/ref_src/
rsync -a --partial --inplace "$ZF_DIR"/SRA_upload/WGS_*.fq.gz "$ZF_DIR/SRA_upload/md5.txt" $MAC:$R/raw/
ssh $MAC "cd $R/raw && [ -e md5.ok ] || { for f in WGS_*.fq.gz; do [ \"\$(grep \" \$f\" md5.txt | cut -d' ' -f1)\" = \"\$(md5 -q \$f)\" ] || { echo MD5 MISMATCH \$f; exit 1; }; done; touch md5.ok; }"
ssh $MAC "pgrep -f mac_zf_remote.sh > /dev/null || grep -q ZF_DONE $R/logs/zf.log 2>/dev/null || { nohup bash $R/scripts/mac_zf_remote.sh >> $R/logs/zf.log 2>&1 & }"
until ssh -o ConnectTimeout=20 $MAC "grep -q ZF_DONE $R/logs/zf.log" 2>/dev/null; do
  ssh -o ConnectTimeout=20 $MAC "pgrep -f mac_zf_remote.sh > /dev/null" 2>/dev/null || { sleep 60; ssh $MAC "grep -q ZF_DONE $R/logs/zf.log || nohup bash $R/scripts/mac_zf_remote.sh >> $R/logs/zf.log 2>&1 &"; }
  sleep 600; done
mkdir -p "$DATA_ROOT/bam/ZF" "$DATA_ROOT/ref/ZF"
rsync -a --partial $MAC:$R/refs/ZF/ref.fa.fai "$DATA_ROOT/ref/ZF/"
for s in Water Skin; do rsync -a --partial --exclude chunks --exclude split $MAC:$R/out/ZF_$s "$DATA_ROOT/bam/ZF/"; done
for s in Water Skin; do "$SCRIPT_DIR/02_bam_mapq_bins.sh" "$DATA_ROOT/bam/ZF/ZF_$s/ZF_$s.mapped.bam" "$DATA_ROOT/bins_mapq/ZF_${s}_bt2" 8; done
echo "MAC ZEBRAFISH DONE $(date '+%F %T')"
