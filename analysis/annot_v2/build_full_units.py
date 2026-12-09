#!/usr/bin/env python3
"""Stage 2: full 45S rDNA repeat units, intergenic spacer (IGS) included, from the arrays in the references.

In each species' candidate regions (rdna/<sp>/cand.fa, barrnap calls in cand.gff), two consecutive 18S genes on
the same strand 8-45 kb apart delimit one full unit (start of one 18S to the start of the next). The unit whose
length is closest to the median of the species is written, oriented with 18S on the plus strand. Crucian carp
has no complete array in the chromosome reference; its gene-only unit (18S-ITS-28S) is kept.

usage: build_full_units.py RDNA_DIR OUT.fa OUT_TABLE.tsv
"""
import os
import sys

import numpy as np
import pandas as pd

MIN_P, MAX_P = 8000, 45000
COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')


def read_fa(path):
    seqs, name, buf = {}, None, []
    for line in open(path):
        if line.startswith('>'):
            if name:
                seqs[name] = ''.join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name:
        seqs[name] = ''.join(buf)
    return seqs


def main():
    rdna, out_fa, out_tab = sys.argv[1:4]
    rows, recs = [], []
    for sp in ('CC', 'CI', 'MP', 'PP'):
        g = pd.read_csv(f'{rdna}/{sp}/cand.gff', sep='\t', comment='#', header=None,
                        names=['seq', 'src', 'type', 'start', 'end', 'score', 'strand', 'ph', 'attr'])
        g = g[g.attr.str.contains('18S_rRNA')].sort_values(['seq', 'start'])
        units = []
        for (seq, strand), x in g.groupby(['seq', 'strand']):
            st, en = x.start.to_numpy(), x.end.to_numpy()
            for i in range(len(x) - 1):
                if strand == '+':
                    a, b = st[i], st[i + 1]                  # 18S start .. next 18S start
                else:
                    a, b = en[i] + 1, en[i + 1] + 1          # minus strand: next unit lies to the left
                p = st[i + 1] - st[i]
                if MIN_P <= p <= MAX_P:
                    units.append((seq, strand, st[i], st[i + 1], en[i], en[i + 1], p))
        if not units:
            print(sp, 'no complete unit'); continue
        u = pd.DataFrame(units, columns=['seq', 'strand', 's1', 's2', 'e1', 'e2', 'period'])
        med = float(np.median(u.period))
        best = u.iloc[(u.period - med).abs().argmin()]
        s = read_fa(f'{rdna}/{sp}/cand.fa')[best.seq]
        if best.strand == '+':
            unit = s[best.s1 - 1:best.s2 - 1]
        else:                                                # 18S on minus: unit = e2 .. e1 reverse complemented
            unit = s[best.e1:best.e2][::-1].translate(COMP)
        recs.append((f'{sp}_45Sfull', unit))
        rows.append({'species': sp, 'units_found': len(u), 'median_period': med, 'min_period': int(u.period.min()),
                     'max_period': int(u.period.max()), 'chosen_from': f'{best.seq}:{best.s1}-{best.s2}({best.strand})',
                     'unit_length': len(unit)})
    jy = read_fa(f'{rdna}/JY_raw/mini.fa')['rDNA45S']
    recs.append(('JY_45Sgenes', jy))
    rows.append({'species': 'JY', 'units_found': 0, 'median_period': np.nan, 'min_period': np.nan, 'max_period': np.nan,
                 'chosen_from': 'rdna/JY_raw/mini.fa rDNA45S (genes only, no array in the reference)', 'unit_length': len(jy)})
    with open(out_fa + '.tmp', 'w') as fh:
        for n, sq in recs:
            fh.write(f'>{n}\n' + '\n'.join(sq[i:i + 80] for i in range(0, len(sq), 80)) + '\n')
    os.replace(out_fa + '.tmp', out_fa)
    pd.DataFrame(rows).to_csv(out_tab, sep='\t', index=False)
    print(pd.DataFrame(rows).to_string(index=False))


if __name__ == '__main__':
    main()
