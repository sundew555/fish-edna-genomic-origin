#!/usr/bin/env python3
"""Put the summaries of several samples (SAMPLE.summary.tsv from summarize.py) side by side.

usage: compare_samples.py OUT.tsv SUMMARY.tsv [SUMMARY.tsv ...]
"""
import sys

import pandas as pd

out, files = sys.argv[1], sys.argv[2:]
if not files:
    sys.exit(__doc__)
cols = {}
for f in files:
    s = pd.read_csv(f, sep='\t', index_col='metric')['value']
    cols[s['sample']] = s.drop('sample')
tab = pd.DataFrame(cols)
tab.to_csv(out, sep='\t', index_label='metric')
print(tab.to_string())
