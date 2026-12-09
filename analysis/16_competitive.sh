#!/usr/bin/env bash
# 计算机模拟混合群落的物种归属（R1-1）：把鲤、鲫、草鱼、青鱼四个参考（染色体+线粒体）拼成一个联合参考，
# 各文库中原先比上本物种参考的 reads 逐条重新比到联合参考（Bowtie2 逐条独立比对，等价于把几个文库物理混合后再比），
# 统计每条 read 被归到哪个物种，以及 MAPQ>=30 时的归属正确率。重点看近缘的鲤与鲫。可续跑。
set -euo pipefail
source "$(dirname "$0")/config.sh"; activate_env
O="$DATA_ROOT/competitive"; mkdir -p "$O/index"
if [ ! -e "$O/index/DONE" ]; then rm -f "$O"/index/ref.*
  { sed 's/^>/>CC|/' "$DATA_ROOT/ref/CC/chromosomes.fa"; sed 's/^>/>JY|/' "$DATA_ROOT/refs/JY/ref.fa"; sed 's/^>/>CI|/' "$DATA_ROOT/ref/CI/chromosomes.fa"; sed 's/^>/>MP|/' "$DATA_ROOT/ref/MP/chromosomes.fa"; } > "$O/joint.fa"
  bowtie2-build --threads ${TB:-6} "$O/joint.fa" "$O/index/ref" > "$O/index/build.log" 2>&1 && touch "$O/index/DONE"; rm -f "$O/joint.fa"
fi
run() { s=$1 bam=$2 frac=$3; [ -s "$O/$s.assign.tsv" ] && return 0
  samtools view -b $frac "$bam" | samtools fastq - 2>/dev/null | bowtie2 -p ${T:-6} -x "$O/index/ref" -U - 2> "$O/$s.bowtie2.log" \
    | samtools view - | awk -v s=$s 'BEGIN{OFS="\t"} {sp=($3=="*")?"unmapped":substr($3,1,2); mt=($3~/NC_001606|NC_002079|NC_010288|NC_011141/)?"mito":"nuc"; q=($5>=30)?"q30":(($5>=1)?"q1":"q0"); c[sp"\t"mt"\t"q]++} END{for(k in c) print s,k,c[k]}' | sort > "$O/$s.assign.tsv.tmp" && mv "$O/$s.assign.tsv.tmp" "$O/$s.assign.tsv"; }
run CC "$DATA_ROOT/bam/small/CC.mapped.sorted.bam" ""
run CI "$DATA_ROOT/bam/small/CI.mapped.sorted.bam" ""
run MP "$DATA_ROOT/bam/small/MP.mapped.sorted.bam" ""
run JY "$DATA_ROOT/bam/JY/JY.mapped.bam" "-s 11.02"
run CA60 "$DATA_ROOT/bam/CA60/CA60.mapped.bam" "-s 11.15"
python3 - "$O" "$PROJ_DIR/results/competitive_assignment.tsv" <<'PY'
import sys, glob, pandas as pd
d = pd.concat([pd.read_csv(f, sep='\t', names=['source', 'assigned', 'compartment', 'mapq', 'n']) for f in glob.glob(sys.argv[1] + '/*.assign.tsv')])
true = {'CC': 'CC', 'CI': 'CI', 'MP': 'MP', 'JY': 'JY', 'CA60': 'JY'}; rows = []
for s, g in d.groupby('source'):
    for lab, sub in (('all reads', g), ('MAPQ>=1', g[g.mapq != 'q0']), ('MAPQ>=30', g[g.mapq == 'q30']), ('mito, all', g[g.compartment == 'mito'])):
        t = sub.groupby('assigned').n.sum(); tot = t.sum(); r = dict(source=s, subset=lab, reads=int(tot), retained=round(tot / g.n.sum(), 3))
        for k in ('CC', 'JY', 'CI', 'MP', 'unmapped'): r['to_' + k + '_%'] = round(100 * t.get(k, 0) / tot, 3) if tot else 0
        r['correct_%'] = r['to_' + true[s] + '_%']; rows.append(r)
out = pd.DataFrame(rows); pd.set_option('display.width', 220); print(out.to_string(index=False)); out.to_csv(sys.argv[2], sep='\t', index=False)
PY
echo "COMPETITIVE DONE $(date '+%F %T')"
