#!/usr/bin/env bash
# Resumable version of trim_map_deep.sh for very deep samples: the raw read pairs are split into
# chunks, and each chunk is trimmed (Trimmomatic) and mapped (Bowtie2) on its own, with the same
# settings as the paper. A chunk is marked done only after its mapped BAM and flagstat are
# complete, so after a shutdown simply rerun the same command: finished chunks are skipped and
# an interrupted chunk is redone from scratch. Read pairs are trimmed and mapped independently,
# so the merged result equals a single run over the whole file.
#
# To keep all cores busy, the next chunk is trimmed (TRIM_THREADS) while the current one is mapped
# (THREADS), and the trimmed reads are written uncompressed to TMP_DIR, best on a fast local disk.
#
# usage: trim_map_chunked.sh SAMPLE R1.fastq.gz R2.fastq.gz REF_DIR OUT_DIR ADAPTERS.fa THREADS [PAIRS_PER_CHUNK]
#   env: TMP_DIR (default OUT_DIR/SAMPLE/chunks), TRIM_THREADS (default 6)
#
# Two machines can share one sample: each chunk is claimed (mkdir CHUNK.claim, owner inside) in
# CLAIM_DIR, the chunks directory of one of them, reached via ssh when CLAIM_HOST is set, and is
# skipped if the other machine claimed it or finished it there. ORDER=reverse works from the
# last chunk backwards. A machine that did not run every chunk stops before merging; copy the
# chunk outputs (BAM, flagstat, logs, DONE) into one chunks/ directory and rerun to merge.
#   env: CLAIM_DIR, CLAIM_HOST, CLAIM_ID (default: short host name), ORDER (forward | reverse),
#        SPLIT_ONLY=1 (split and stop)
# outputs in OUT_DIR/SAMPLE: SAMPLE.mapped.bam(.bai), SAMPLE.flagstat (summed), SAMPLE.trim_summary.tsv,
#                            chunks/ (per-chunk logs, flagstat and BAMs)
set -euo pipefail
S=$1 R1=$2 R2=$3 REF=$4 OUT=$5 ADAPTERS=$6 T=$7 N=${8:-13000000}
ZCAT=${ZCAT:-zcat} SPLIT=${SPLIT:-split}   # macOS: ZCAT="pigz -dc" SPLIT=gsplit
TT=${TRIM_THREADS:-6}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
D="$OUT/$S"; K="$D/chunks"; SP="$D/split"; TMP=${TMP_DIR:-$K}; mkdir -p "$K" "$SP" "$TMP"
log() { echo "[$(date '+%F %T')] $S: $*"; }

# 1. split raw reads (redone as a whole if interrupted)
if [ ! -e "$SP/DONE" ]; then
  log "splitting into chunks of $N pairs"
  rm -f "$SP"/*.gz
  L=$((N * 4))
  $ZCAT "$R1" | $SPLIT -d -a 3 -l $L --filter='pigz -1 -p 2 > $FILE.fq.gz' - "$SP/r1_" &
  $ZCAT "$R2" | $SPLIT -d -a 3 -l $L --filter='pigz -1 -p 2 > $FILE.fq.gz' - "$SP/r2_" &
  wait
  [ "$(ls "$SP"/r1_*.fq.gz | wc -l)" = "$(ls "$SP"/r2_*.fq.gz | wc -l)" ]
  touch "$SP/DONE"
fi
[ -z "${SPLIT_ONLY:-}" ] || exit 0                    # SPLIT_ONLY=1: only prepare the chunks

# 2. trim + map each chunk; a chunk's trimmed reads are complete once its TRIMMED marker exists
trim() {   # trim CHUNK THREADS
  local i=$1 tmp="$TMP/tmp_$1" c="$K/$1"
  [ -e "$tmp/TRIMMED" ] && return 0
  rm -rf "$tmp"; mkdir -p "$tmp"
  log "chunk $i: trim"
  trimmomatic PE -threads "$2" -phred33 "$SP/r1_$i.fq.gz" "$SP/r2_$i.fq.gz" \
    "$tmp/c1.fq" "$tmp/u1.fq" "$tmp/c2.fq" "$tmp/u2.fq" \
    ILLUMINACLIP:"$ADAPTERS":2:30:10 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36 \
    2> "$c.trimmomatic.log"
  grep -q "Completed successfully" "$c.trimmomatic.log"
  touch "$tmp/TRIMMED"
  log "chunk $i: trimmed"
}
ME=${CLAIM_ID:-$(hostname -s)}
claim() {   # succeeds if chunk $1 is ours to do
  [ -n "${CLAIM_DIR:-}" ] || return 0
  local cmd="cd '$CLAIM_DIR' && [ ! -e $1.DONE ] && { { mkdir $1.claim 2>/dev/null && echo $ME > $1.claim/owner; } || [ \"\$(cat $1.claim/owner 2>/dev/null)\" = $ME ]; }"
  if [ -n "${CLAIM_HOST:-}" ]; then ssh -o ConnectTimeout=20 "$CLAIM_HOST" "$cmd"; else bash -c "$cmd"; fi
}
todo=()
for f in "$SP"/r1_*.fq.gz; do
  i=$(basename "$f" .fq.gz); i=${i#r1_}
  [ -e "$K/$i.DONE" ] || todo+=("$i")
done
if [ "${ORDER:-forward}" = reverse ]; then
  r=(); for ((x = ${#todo[@]} - 1; x >= 0; x--)); do r+=("${todo[$x]}"); done; todo=("${r[@]}")
fi
pick() {   # index of the first chunk from $1 on that we can claim (or past the end)
  local n=$1
  while [ "$n" -lt ${#todo[@]} ] && ! claim "${todo[$n]}"; do n=$((n + 1)); done
  echo "$n"
}
n=$(pick 0)
while [ "$n" -lt ${#todo[@]} ]; do
  i=${todo[$n]}; c="$K/$i"; tmp="$TMP/tmp_$i"
  trim "$i" "$T"                                      # only if not trimmed ahead
  m=$(pick $((n + 1))); next=${todo[$m]:-}; tp=
  if [ -n "$next" ]; then trim "$next" "$TT" & tp=$!; fi
  log "chunk $i: map"
  bowtie2 -p "$T" -x "$REF/index/ref" -1 "$tmp/c1.fq" -2 "$tmp/c2.fq" -U "$tmp/u1.fq,$tmp/u2.fq" \
      2> "$c.bowtie2.log" \
    | tee >(samtools flagstat - > "$c.flagstat.tmp") \
    | samtools view -u -F 4 - \
    | samtools sort -@ 2 -m 1G -T "$tmp/sort" -o "$c.mapped.bam.tmp" -
  sleep 3
  grep -q "overall alignment rate" "$c.bowtie2.log" && grep -q "in total" "$c.flagstat.tmp"
  mv "$c.flagstat.tmp" "$c.flagstat"; mv "$c.mapped.bam.tmp" "$c.mapped.bam"
  rm -rf "$tmp"
  touch "$c.DONE"
  log "chunk $i: $(grep -m1 'overall alignment rate' "$c.bowtie2.log")"
  [ -z "$tp" ] || wait "$tp"
  n=$m
done
missing=$(for f in "$SP"/r1_*.fq.gz; do i=$(basename "$f" .fq.gz); i=${i#r1_}; [ -e "$K/$i.DONE" ] || echo "$i"; done)
if [ -n "$missing" ]; then log "my chunks are done; not here yet: $(echo $missing)"; exit 0; fi

# 3. merge
log "merging"
samtools merge -f -@ "$T" -o "$D/$S.mapped.bam" "$K"/*.mapped.bam
samtools index "$D/$S.mapped.bam"
python3 - "$K" "$D/$S" <<'EOF'
import glob, re, sys
k, out = sys.argv[1], sys.argv[2]
# flagstat: sum the "QC-passed + QC-failed" counts line by line
tot = None
for f in sorted(glob.glob(f'{k}/*.flagstat')):
    rows = [re.match(r'(\d+) \+ (\d+) (.*)', l).groups() for l in open(f) if re.match(r'\d+ \+ \d+', l)]
    vals = [(int(a), int(b), rest) for a, b, rest in rows]
    tot = vals if tot is None else [(x + a, y + b, r) for (x, y, r), (a, b, _) in zip(tot, vals)]
with open(out + '.flagstat', 'w') as fh:
    for a, b, r in tot:
        r = re.sub(r'\([^()]*%[^()]*\)', '', r).strip()     # drop per-chunk percentages
        fh.write(f'{a} + {b} {r}\n')
# Trimmomatic: sum the summary line
keys = ['Input Read Pairs', 'Both Surviving', 'Forward Only Surviving', 'Reverse Only Surviving', 'Dropped']
s = dict.fromkeys(keys, 0)
for f in sorted(glob.glob(f'{k}/*.trimmomatic.log')):
    line = [l for l in open(f) if l.startswith('Input Read Pairs')][0]
    for key in keys:
        s[key] += int(re.search(re.escape(key) + r': (\d+)', line).group(1))
with open(out + '.trim_summary.tsv', 'w') as fh:
    for key in keys:
        fh.write(f'{key}\t{s[key]}\n')
    clean = 2 * s['Both Surviving'] + s['Forward Only Surviving'] + s['Reverse Only Surviving']
    fh.write(f'clean_reads\t{clean}\n')
n = s['Input Read Pairs']
pct = lambda x: f'{100 * x / n:.2f}%'
with open(out + '.trimmomatic.log', 'w') as fh:     # summed, in Trimmomatic's own format
    fh.write(f"Input Read Pairs: {n} Both Surviving: {s['Both Surviving']} ({pct(s['Both Surviving'])}) "
             f"Forward Only Surviving: {s['Forward Only Surviving']} ({pct(s['Forward Only Surviving'])}) "
             f"Reverse Only Surviving: {s['Reverse Only Surviving']} ({pct(s['Reverse Only Surviving'])}) "
             f"Dropped: {s['Dropped']} ({pct(s['Dropped'])})\nTrimmomaticPE: Completed successfully\n")
EOF
for f in "$K"/*.bowtie2.log; do echo "== chunk $(basename "$f" .bowtie2.log)"; cat "$f"; done > "$D/$S.bowtie2.log"
log "done: $(sed -n 's/ + 0 primary mapped.*//p' "$D/$S.flagstat") primary mapped"
