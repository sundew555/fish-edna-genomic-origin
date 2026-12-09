#!/usr/bin/env bash
# 两色化学测序仪的 poly-G 假 reads 会堆在参考基因组的长 G/C 均聚物上（公共鲑鱼数据里读数最高的窗口就是这样）。
# 这里检查各文库"超过线粒体"的窗口里有多少含 ≥20 bp 的 G/C 均聚物（只看染色体，不含未挂载 scaffold NW_*）。
set -euo pipefail
source "$(dirname "$0")/config.sh"; activate_env; D=$DATA_ROOT; T=$(mktemp -d)
chk() { lab=$1 bins=$2 fa=$3 mt=$4; mtlen=$(awk -v m=$mt '$1==m{print $2}' $fa.fai); thr=$(cat $bins/*.tsv | awk -v m=$mt -v L=$mtlen '$1==m{s+=$3} END{print s/L*1000}')
  cat $bins/*.tsv | awk -v m=$mt -v t=$thr '$1!=m && $1 !~ /^NW_/ && $3>t{print $1":"$2+1"-"$2+1000}' > $T/$lab.hot
  samtools faidx $fa -r $T/$lab.hot | python3 -c "
import sys,re
n=None;s={}
for l in sys.stdin:
    if l[0]=='>': n=l[1:].strip(); s[n]=''
    else: s[n]+=l.strip().upper()
bad=[(k,max([len(x) for x in re.findall('G+|C+',q)] or [0])) for k,q in s.items()]
print('$lab','bins_above_mito',len(s),'with_GC_homopolymer>=20:',sum(1 for k,v in bad if v>=20),'>=12:',sum(1 for k,v in bad if v>=12), ' '.join(k for k,v in bad if v>=20))"; }
{ chk CC $D/bins_mapq/CC_bt2 $D/ref/CC/chromosomes.fa NC_001606.1; chk CI $D/bins_mapq/CI_bt2 $D/ref/CI/chromosomes.fa NC_010288.1; chk MP $D/bins_mapq/MP_bt2 $D/ref/MP/chromosomes.fa NC_011141.1
  chk JY $D/bins_mapq/JY_bt2 $D/refs/JY/ref.fa NC_002079.1; chk CA60 $D/bins_mapq/CA60_bt2 $D/refs/JY/ref.fa NC_002079.1; chk PP $D/bins_mapq/PP_bt2 $D/refs/PP/ref.fa MW007386.1; } | tee "$PROJ_DIR/results/polyG_check.txt"; rm -rf $T
