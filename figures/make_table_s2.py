#!/usr/bin/env python3
"""Table S2: qPCR primers of the 24 common carp loci used to validate bin-level read densities (Figure 5a).

Takes the loci of the qPCR table (sample codes a1-a5, b1-b5, b6-b10, c1-c5, d1-d5, m1-m5 = read-count group and
primer number) and the primer-design table (one row per designed bin, in primer-number order within each group),
locates both primers in the bin sequence of the reference (mitogenome: the GenBank record, as in the design)
and reports the amplicon position.

usage: make_table_s2.py tidy_qpcr_reads.csv primers_with_reads.csv seq_info.tsv chromosomes.fa mito.fa OUT.xlsx
"""
import os
import re
import subprocess
import sys

import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Alignment, Font
from openpyxl.utils import get_column_letter

SAMTOOLS = os.environ.get('SAMTOOLS', os.path.expanduser('~/miniconda3/envs/asm/bin/samtools'))
# qPCR group prefix -> (design file prefix, read class shown in the table, first primer number in that file)
GROUPS = {'a': ('a0-50', '0–50', 1), 'b': ('b50-100', '50–100', 1), 'B': ('b100-500', '100–500', 6),
          'c': ('c500-1000', '500–1,000', 1), 'd': ('d1000+', '> 1,000', 1), 'm': ('线粒体', 'Mitogenome', 1)}
TITLE = 'Table S2. qPCR primers for the 24 common carp loci used to validate bin-level read densities (Figure 5a).'
NOTE = ('Loci were chosen from five read-count classes of nuclear 1-kb bins and from the mitogenome (Section 2.6). '
        'Bin: chromosome : bin number (MT, mitogenome); start and end are 0-based coordinates on the reference '
        '(GCF_018340385.1; mitogenome NC_001606.1). Reads: reads in the bin in the common carp sample. Amplicon: '
        'position of the PCR product on the reference, from the 5′ end of the forward primer to the 5′ end of the '
        'reverse primer.')
COMP = str.maketrans('ACGT', 'TGCA')


def revcomp(s):
    return s.translate(COMP)[::-1]


def fetch(fa, region):
    out = subprocess.run([SAMTOOLS, 'faidx', fa, region], capture_output=True, text=True, check=True).stdout
    return ''.join(out.split('\n')[1:]).upper()


def locate(seq, fwd, rev, offset, size, start, end):
    """Amplicon start and end (0-based, half-open) of the primer pair that gives the designed product,
    preferring a product inside the bin (rDNA bins repeat the primer sites in neighbouring bins)."""
    hits = lambda s: [m.start() for m in re.finditer(f'(?={s})', seq)]
    found = [(offset + i, offset + j + len(r))
             for f, r in ((fwd, revcomp(rev)), (rev, revcomp(fwd)))
             for i in hits(f) for j in hits(r) if j + len(r) - i == size]
    if not found:
        raise ValueError(f'primer pair {fwd}/{rev} not found')
    return max(found, key=lambda a: min(a[1], end) - max(a[0], start))


def main():
    tidy_file, design_file, info_file, chrom_fa, mito_fa, out = sys.argv[1:7]
    q = pd.read_csv(tidy_file).dropna(subset=['qpcr_copies', 'reads'])
    loci = q.groupby('sample', sort=False).agg(reads=('reads', 'first'), group=('group', 'first')).reset_index()
    design = pd.read_csv(design_file).dropna(subset=['left_primer'])
    design['prefix'] = design['文件名'].str.replace('_primers_improved.xlsx', '', regex=False)
    label = pd.read_csv(info_file, sep='\t').set_index('id').label.astype(str)
    rows = []
    for r in loci.itertuples():
        g, n = r.sample[0], int(r.sample[1:])
        key = 'B' if g == 'b' and n >= 6 else g
        prefix, cls, first = GROUPS[key]
        d = design[design.prefix == prefix].iloc[n - first]
        if d['reads数'] != r.reads:
            raise SystemExit(f'{r.sample}: read count {r.reads} does not match design row {d.sequence_id}')
        sid, b = d['染色体名称'], int(d['bin名称'].replace('bin', ''))
        start, end = (b - 1) * 1000, b * 1000
        fa = mito_fa if key == 'm' else chrom_fa
        lo = max(start - 200, 0)
        a0, a1 = locate(fetch(fa, f'{sid}:{lo + 1}-{end + 200}'), d.left_primer, d.right_primer, lo,
                        int(d.product_size), start, end)
        rows.append({'Locus': r.sample, 'Read class': cls, 'Bin': f'{label[sid]} : {b}', 'Sequence': sid,
                     'Start (bp)': start, 'End (bp)': end, 'Reads': int(r.reads),
                     'Forward primer (5′–3′)': d.left_primer, 'Reverse primer (5′–3′)': d.right_primer,
                     'Amplicon (bp)': a1 - a0, 'Amplicon start (bp)': a0, 'Amplicon end (bp)': a1})
    tab = pd.DataFrame(rows)
    order = {c: i for i, c in enumerate(['0–50', '50–100', '100–500', '500–1,000', '> 1,000', 'Mitogenome'])}
    tab = tab.sort_values(['Read class', 'Reads'], key=lambda s: s.map(order) if s.name == 'Read class' else s)
    tab.to_csv(out.rsplit('.', 1)[0] + '.tsv', sep='\t', index=False)

    wb = Workbook()
    ws = wb.active
    ws.title = 'Table S2'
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
    ws.row_dimensions[n].height = 60
    widths = [7, 12, 13, 13, 11, 11, 8, 24, 26, 10, 12, 12]
    for i, w in enumerate(widths, 1):
        ws.column_dimensions[get_column_letter(i)].width = w
    for c in ws['H'] + ws['I']:
        if c.row > 2 and c.row < n:
            c.font = Font(name='Courier New')
    ws.freeze_panes = 'C3'
    wb.save(out)
    print(tab.to_string(index=False))
    print('->', out, len(tab), 'loci')


if __name__ == '__main__':
    main()
