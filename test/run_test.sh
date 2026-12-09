#!/usr/bin/env bash
# End-to-end test on synthetic data (about a minute). Needs the conda environment.
# usage: bash test/run_test.sh [WORK_DIR]   (default: a new temporary directory)
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
W="${1:-$(mktemp -d)}"; mkdir -p "$W"
python3 "$HERE/make_toy_data.py" "$W/data"
bash "$HERE/../scripts/adapter_check.sh" -n 20000 "$W/data/toy_R1.fastq.gz" "$W/data/toy_R2.fastq.gz"
bash "$HERE/../run_all.sh" -i "$W/data/samples.tsv" -o "$W/out" -t 4

python3 - "$W/out" <<'EOF'
import sys
import pandas as pd
o = sys.argv[1]
info = pd.read_csv(f'{o}/refs/testus/seq_info.tsv', sep='\t')
assert list(info.type) == ['chromosome'] * 3 + ['mito'], info          # unplaced scaffold left out
assert list(info.label) == ['1', '2', '3', 'MT'], info
bins = pd.read_csv(f'{o}/toy/toy.bin_counts.tsv', sep='\t', header=None)
assert len(bins) == 60 + 40 + 25 + 17, len(bins)
top = pd.read_csv(f'{o}/toy/toy.top_bins.tsv', sep='\t')
assert top.label.iloc[0].startswith('MT_bin') or top.label.iloc[0] in ('2_bin11', '2_bin12'), top.head()
hot = pd.read_csv(f'{o}/toy/toy.hotspots.tsv', sep='\t')
assert set(hot.label) >= {'2_bin11', '2_bin12'} and hot.gene_biotypes.str.contains('rRNA').all(), hot
mg = pd.read_csv(f'{o}/toy/toy.mito_genes.tsv', sep='\t')
assert len(mg) == 8 and mg.reads.gt(0).all(), mg
s = pd.read_csv(f'{o}/toy/toy.summary.tsv', sep='\t', index_col=0)['value']
assert float(s['mito_vs_chromosome_density_min_fold']) > 5, s
print('all checks passed')
EOF
# down-sampling: the per-alignment table must reproduce the bin counts; clean reads from the Trimmomatic log
python3 "$HERE/../scripts/bam_to_reads.py" "$W/out/toy/toy.mapped.bam" "$W/out/refs/testus" "$W/toy.npz" \
  --check "$W/out/toy/toy.bin_counts.tsv" | grep -q 'identical to bedtools coverage -counts: True'
CLEAN=$(awk '/Both Surviving/{print 2*$7 + $12 + $17}' "$W/out/toy/toy.trimmomatic.log")
python3 "$HERE/../scripts/depth_metrics.py" -o "$W/depth" --reps 2 --depths 5e3,2e4 \
  "toy:$W/toy.npz:$W/out/refs/testus:$CLEAN:$W/data/mito.gb" > /dev/null
python3 - "$W/depth/depth_metrics_summary.tsv" <<'EOF'
import sys
import pandas as pd
d = pd.read_csv(sys.argv[1], sep='\t')
assert set(d.clean_reads) >= {5000, 20000}, d
print('down-sampling checks passed')
EOF
echo "test output kept in $W"
