#!/usr/bin/env python3
"""Table S3: qPCR copy numbers of the 24 common carp loci (three technical replicates each), the data of Figure 5a.

Takes the tidy qPCR table (sample, qpcr_copies, reads, group; the input of fig5_qpcr.py) and the Table S2 .tsv
(make_table_s2.py) for the read class and bin of each locus.

usage: make_table_s3.py tidy_qpcr_reads.csv tableS2_qpcr_primers.tsv OUT.xlsx
"""
import sys

import numpy as np
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Alignment, Font
from openpyxl.utils import get_column_letter

TITLE = 'Table S3. qPCR copy numbers of the 24 common carp loci used to validate bin-level read densities (Figure 5a).'
NOTE = ('Each locus was quantified in the common carp water sample in three technical replicates (Section 2.6); copy '
        'numbers are on the scale of Figure 5a. Locus, read class and bin as in Table S2. Reads: reads in the bin in '
        'the common carp sample. Geometric mean: mean of the three replicates on a log scale.')


def main():
    tidy_file, s2_file, out = sys.argv[1:4]
    q = pd.read_csv(tidy_file).dropna(subset=['qpcr_copies', 'reads'])
    s2 = pd.read_csv(s2_file, sep='\t').set_index('Locus')
    rows = []
    for locus, t in q.groupby('sample', sort=False):
        c = t.qpcr_copies.to_numpy()
        if len(c) != 3 or t.reads.nunique() != 1 or int(t.reads.iloc[0]) != s2.at[locus, 'Reads']:
            raise SystemExit(f'{locus}: expected three replicates and the read count of Table S2')
        rows.append({'Locus': locus, 'Read class': s2.at[locus, 'Read class'], 'Bin': s2.at[locus, 'Bin'],
                     'Reads': int(t.reads.iloc[0]),
                     **{f'Replicate {i}': round(float(v), 1) for i, v in enumerate(c, 1)},
                     'Geometric mean': round(float(np.exp(np.log(c).mean())), 1)})
    tab = pd.DataFrame(rows).set_index('Locus').loc[s2.index].reset_index()  # Table S2 order
    tab.to_csv(out.rsplit('.', 1)[0] + '.tsv', sep='\t', index=False)

    wb = Workbook()
    ws = wb.active
    ws.title = 'Table S3'
    ws.append([TITLE])
    ws['A1'].font = Font(bold=True)
    ws.append(list(tab.columns))
    for c in ws[2]:
        c.font = Font(bold=True)
        c.alignment = Alignment(wrap_text=True, vertical='top')
    for row in tab.itertuples(index=False):
        ws.append(list(row))
    ws.append([])
    ws.append([NOTE])
    n = ws.max_row
    ws.merge_cells(start_row=n, start_column=1, end_row=n, end_column=len(tab.columns))
    ws.cell(n, 1).alignment = Alignment(wrap_text=True, vertical='top')
    ws.row_dimensions[n].height = 45
    for i, w in enumerate([7, 12, 13, 8, 12, 12, 12, 14], 1):
        ws.column_dimensions[get_column_letter(i)].width = w
    for row in ws.iter_rows(min_row=3, max_row=n - 2, min_col=5, max_col=8):
        for c in row:
            c.number_format = '#,##0.0'
    ws.freeze_panes = 'B3'
    wb.save(out)
    print(tab.to_string(index=False))
    print('->', out, len(tab), 'loci')


if __name__ == '__main__':
    main()
