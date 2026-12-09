#!/usr/bin/env bash
# 为任意鱼种建"45S rDNA 单元 + 线粒体基因组"小参考（可续跑）：
#   下载 NCBI 基因组 → 用斑马鱼 18S 定位候选位点 → barrnap 注释 → 取 18S 起点到 28S 终点（两侧各 500 bp）→ 加线粒体。
# 用法：21_build_rdna_mini.sh 标签 基因组编号(GCF_/GCA_) 线粒体编号
# 产物：$DATA_ROOT/pubmini/标签/{mini.fa, unit.features.tsv, unit.region}
set -euo pipefail
source "$(dirname "$0")/config.sh"; source "$HOME/miniconda3/etc/profile.d/conda.sh"; conda activate edna_remap
L=$1 ACC=$2 MT=$3; O="$DATA_ROOT/pubmini/$L"; mkdir -p "$O"; cd "$O"
[ -s mini.fa ] && [ -s unit.features.tsv ] && { echo "$L 已建好"; exit 0; }
if [ ! -s genome.fna.fai ]; then
  [ -s g.zip ] || { datasets download genome accession "$ACC" --include genome --filename g.zip.tmp --no-progressbar && mv g.zip.tmp g.zip; }
  unzip -p g.zip 'ncbi_dataset/data/*/*.fna' > genome.fna.tmp && mv genome.fna.tmp genome.fna && samtools faidx genome.fna && rm -f g.zip
fi
Z="$DATA_ROOT/rdna/ZF/mini.fa"; samtools faidx "$Z" rDNA45S_A:501-2385 > probe18S.fa
"$HOME/miniconda3/envs/asm/bin/minimap2" -t 8 -x asm20 genome.fna probe18S.fa 2> /dev/null | awk '$11>=1200{OFS="\t"; s=$8-13000; if(s<0)s=0; e=$9+13000; if(e>$7)e=$7; print $6,s,e}' | sort -k1,1 -k2,2n | bedtools merge -i - | awk 'NR<=60' > cand.bed
[ -s cand.bed ] || { echo "$L：基因组里没找到 18S"; exit 1; }
awk '{print $1":"$2+1"-"$3}' cand.bed | xargs samtools faidx genome.fna > cand.fa
conda activate barrnap09; barrnap --kingdom euk --threads 8 --quiet cand.fa > cand.gff 2> /dev/null; conda activate edna_remap
python3 - <<'PY'
import re
g = {}
for l in open('cand.gff'):
    if l.startswith('#'): continue
    f = l.rstrip('\n').split('\t'); n = re.search('Name=([^;]+)', f[8]).group(1)
    g.setdefault(f[0], []).append((int(f[3]), int(f[4]), f[6], n, 'partial' in f[8]))
best = None
for c, fs in g.items():
    for a in fs:
        if a[3] != '18S_rRNA' or a[4]: continue
        for b in fs:
            if b[3] != '28S_rRNA' or b[2] != a[2] or b[1] - b[0] < 2500: continue
            lo, hi = (a[0], b[1]) if a[2] == '+' else (b[0], a[1])
            if not 5000 < hi - lo < 14000: continue
            if (a[2] == '+' and b[0] < a[1]) or (a[2] == '-' and b[1] > a[0]): continue
            score = (not b[4], -(hi - lo))                      # 优先 28S 完整，其次单元最短（中间没有插入片段）
            if best is None or score > best[0]: best = (score, c, a[2], lo, hi)
if not best: raise SystemExit('没找到完整的 18S..28S 单元')
_, c, st, lo, hi = best; m = re.match(r'(.+):(\d+)-(\d+)$', c); off = int(m.group(2)); L = int(m.group(3))
a = max(1, off + lo - 1 - 500); b = min(L, off + hi - 1 + 500)
open('unit.region', 'w').write(f'{m.group(1)}:{a}-{b}\t{st}\n'); print('rDNA unit', m.group(1), a, b, st, b - a + 1, 'bp')
PY
read REG ST < unit.region
{ if [ "$ST" = "-" ]; then samtools faidx -i genome.fna "$REG"; else samtools faidx genome.fna "$REG"; fi | sed '1s/.*/>rDNA45S/'
  curl -s --retry 5 --max-time 120 "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=$MT&rettype=fasta" | sed "1s/.*/>mito_$MT/"; } > mini.fa.tmp
[ "$(grep -c '>' mini.fa.tmp)" = 2 ] || { echo "$L：线粒体下载失败"; exit 1; }
mv mini.fa.tmp mini.fa; samtools faidx mini.fa
conda activate barrnap09; barrnap --kingdom euk --quiet mini.fa 2> /dev/null | grep -v '^#' | awk 'BEGIN{OFS="\t"} $1=="rDNA45S"{match($9,/Name=[^;]+/); print $1,$4,$5,$7,substr($9,RSTART+5,RLENGTH-5)}' > unit.features.tsv
cat unit.features.tsv; cut -f1,2 mini.fa.fai; rm -f genome.fna genome.fna.fai cand.fa
