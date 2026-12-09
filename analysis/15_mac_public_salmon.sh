#!/usr/bin/env bash
# 本机驱动（可重跑）：在 Mac mini 上启动公共数据验证（见 mac_public_salmon_remote.sh），跑完拉回 mapped BAM 和参考索引表，并统计窗口读数。
set -euo pipefail
source "$(dirname "$0")/config.sh"
MAC=${MAC:?set MAC=user@host of the remote worker}; R=/Volumes/data/work/edna_public_2612
ssh $MAC "mkdir -p $R/scripts $R/adapters $R/logs"
printf '%s\n' SRR32609205 SRR32609208 SRR32609221 SRR32609228 SRR32609232 SRR32609236 SRR32609245 SRR32609246 SRR32609247 SRR32609248 SRR32609254 SRR32609263 SRR32609211 SRR32609222 SRR32609230 | ssh $MAC "cat > $R/runs.txt"
rsync -a "$SCRIPT_DIR/mac_public_salmon_remote.sh" "$PROJ_DIR/scripts/trim_map_chunked.sh" $MAC:$R/scripts/
rsync -a "$PROJ_DIR/adapters/TruSeq3-PE.fa" $MAC:$R/adapters/truseq3.fa
st() { ssh -o ConnectTimeout=20 $MAC "grep -q PUBLIC_DONE $R/logs/public.log 2>/dev/null && echo done || { pgrep -f mac_public_salmon_remote.sh > /dev/null && echo running || echo stopped; }" 2>/dev/null || echo unreachable; }
while :; do s=$(st); [ "$s" = done ] && break; [ "$s" = stopped ] && ssh $MAC "nohup bash $R/scripts/mac_public_salmon_remote.sh >> $R/logs/public.log 2>&1 &"; sleep 600; done
mkdir -p "$DATA_ROOT/bam/public" "$DATA_ROOT/refs/SS"
rsync -a --partial $MAC:$R/refs/SS/ref.fa.fai "$DATA_ROOT/refs/SS/"
rsync -a --partial --exclude chunks --exclude split $MAC:$R/out/ "$DATA_ROOT/bam/public/"
activate_env
for b in "$DATA_ROOT"/bam/public/*/*.mapped.bam; do r=$(basename "$b" .mapped.bam); "$SCRIPT_DIR/02_bam_mapq_bins.sh" "$b" "$DATA_ROOT/bins_mapq/pub_$r" 8; done
echo "MAC PUBLIC DONE $(date '+%F %T')"
