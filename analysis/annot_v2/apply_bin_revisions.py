#!/usr/bin/env python3
"""Apply checked class revisions (from the peak-based re-annotation, analysis/annot_v2) to the bin annotation
tables. Each revision names sample, bin, the class it replaces (checked before applying) and the new class,
label and evidence. Rows of the tables that match are rewritten in place.
usage: apply_bin_revisions.py REVISIONS.tsv TABLE.tsv [TABLE.tsv ...]
"""
import sys

import pandas as pd


def main():
    rev = pd.read_csv(sys.argv[1], sep='\t')
    for path in sys.argv[2:]:
        t = pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False)
        n = 0
        for r in rev.itertuples():
            m = (t['sample'] == r.sample) & (t['bin'] == r.bin)
            if not m.any():
                continue
            cur = t.loc[m, 'func'].iloc[0]
            if cur == r.new_func:
                continue
            if cur != r.old_func:
                raise SystemExit(f'{path}: {r.sample} {r.bin} is {cur}, expected {r.old_func}')
            t.loc[m, ['func', 'label', 'evidence']] = [r.new_func, r.new_label, r.new_evidence]
            n += int(m.sum())
        t.to_csv(path, sep='\t', index=False)
        print(path, n, 'rows revised')


if __name__ == '__main__':
    main()
