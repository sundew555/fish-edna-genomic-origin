#!/usr/bin/env python3
"""Table S1: homology annotation of the 30 densest 1-kb bins of each species (the bins of Figure S4).

Reads the per-bin classes and evidence of top_bins_function.py and the megablast table of fig3_top_bins.py,
rewrites the evidence as short phrases (one per source) and writes an .xlsx (and a .tsv copy).
Uncurated Dfam TE labels on rDNA bins are left out (they are rDNA consensus sequences, see top_bins_function.py),
as are blastx matches to yeast ORFs that lie within rDNA (TAR1, ART2).

usage: make_table_s1.py fig3_function.tsv fig3_annotation.tsv OUT.xlsx
"""
import re
import sys

import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Alignment, Font
from openpyxl.utils import get_column_letter

import species_data as sd

CLASS = {'mito': 'Mitochondrial gene', 'rDNA45': '45S rDNA', 'rDNA5S': '5S rDNA', 'satellite': 'Satellite DNA',
         'smallRNA': 'tRNA/snRNA genes', 'TE': 'Transposable element', 'none': 'No annotation'}
BLAST = {'rRNA': 'rDNA', 'rDNA_like': 'rDNA-like', 'other': 'other hit', 'none': 'no hit', 'mito': 'mitochondrial'}
TITLE = ('Table S1. Homology annotation of the 30 1-kb bins with the highest read counts in each species '
         '(the bins of Figure S4).')
NOTE = ('Bin: chromosome : bin number (MT, mitogenome); start and end are 0-based coordinates on the reference. '
        'BRD: reads in the bin relative to the mean nuclear bin of the sample. Class and annotation follow the rules '
        'in Section 2.5. Evidence sources: gene model, reference genome annotation; Rfam, Infernal cmscan vs Rfam 15.1; '
        'Dfam, RepeatMasker with Dfam 3.9; TRF, Tandem Repeats Finder; blastn, similarity to the spacer bins of a 45S '
        'rDNA array; blastx, DIAMOND vs Swiss-Prot. Megablast: best accepted hit against NCBI core_nt (identity and '
        'query coverage > 90%) and its class used in the earlier annotation (rDNA-like, ribosomal DNA hit at '
        'identity > 80% and coverage > 50%). Class labels of uncurated Dfam families are assigned automatically; the '
        'crucian carp family labelled LTR/DIRS is a consensus that contains the 263-bp satellite array (19.6 copies). '
        'Uncurated Dfam labels on rDNA bins and blastx matches to yeast ORFs lying within rDNA are omitted.')


def evidence(r):
    out = []
    for e in str(r.evidence).split('; '):
        if e.startswith('rRNA genes: '):
            out.append('gene model/Rfam/Dfam: ' + e[len('rRNA genes: '):].replace(',', ', ') + ' rRNA')
        elif e.startswith('5S rRNA genes'):
            out.append('gene model/Rfam/Dfam: 5S rRNA genes')
        elif e.startswith('repeat unit '):
            out.append('TRF: ' + e.replace('repeat unit ', '').replace(' bp', '-bp') + ' unit')
        elif e.startswith('within '):
            out.append('position: ' + e.replace('within ', '≤ ').replace('annotated ', ''))
        elif e.startswith('megablast: '):
            out.append('megablast: rDNA unit')
        elif e.startswith('blastn to rDNA spacer bin '):
            m = re.match(r'blastn to rDNA spacer bin (\w+)\|(\w+?)_bin(\d+): (\d+)% over (\d+) bp', e)
            out.append(f'blastn: {m[4]}% identity over {m[5]} bp to rDNA spacer ({sd.NAME[m[1]].lower()} '
                       f'{m[2]} : {m[3]})')
        elif e.startswith('TRF period '):
            m = re.match(r'TRF period (\d+), ([\d.]+) copies', e)
            out.append(f'TRF: {m[1]}-bp unit, {float(m[2]):.1f} copies')
        elif e.startswith('tandem repeat period '):
            if r.func not in ('rDNA5S', 'satellite'):
                out.append('TRF: ' + e.replace('tandem repeat period ', '') + '-bp unit')
        elif e.startswith('small RNA genes: '):
            out.append('gene model/Rfam/Dfam: ' + r.label.split(';')[0])
        elif e.startswith('Dfam TE: ') or e.startswith('Dfam: '):
            if r.func in ('rDNA45', 'rDNA5S') and not r.label.count(';'):
                continue
            items = re.findall(r'([\w/-]+) (\d+) ?bp', e.split(': ', 1)[1])
            out.append('Dfam: ' + ', '.join(f'{c} ({bp} bp)' for c, bp in items))
        elif e.startswith('Swiss-Prot'):
            if re.search(r'TAR1|ART2', e):
                continue
            out.append('blastx: ' + e.replace('Swiss-Prot: ', '').split(' (')[0])
        elif e.startswith('mitogenome'):
            out.append('mitogenome GenBank annotation')
        elif e:
            out.append(e)
    return '; '.join(dict.fromkeys(out))


def megablast(r):
    if r.type == 'mito':
        return ''
    if not isinstance(r.stitle, str):
        return BLAST.get(r.blast_class, r.blast_class)
    t = re.sub(r'^PREDICTED: ', '', r.stitle)
    t = t if len(t) <= 90 else t[:88].rsplit(' ', 1)[0] + ' …'
    return f'{BLAST[r.blast_class]}: {t} ({r.pident:.1f}%)'


def main():
    func_file, ann_file, out = sys.argv[1:4]
    f = pd.read_csv(func_file, sep='\t')
    f['evidence'] = f.evidence.fillna('')
    a = pd.read_csv(ann_file, sep='\t')[['sample', 'bin', 'stitle', 'pident', 'fold']]
    t = f.merge(a, on=['sample', 'bin'], how='left')
    order = {c: i for i, c in enumerate(sd.CODES)}
    t = t.sort_values(['sample', 'rank'], key=lambda s: s.map(order) if s.name == 'sample' else s)
    tab = pd.DataFrame({
        'Species': t['sample'].map(lambda c: sd.NAME[c]),
        'Rank': t['rank'],
        'Bin': t.bin.str.replace('_bin', ' : '),
        'Sequence': t['id'],
        'Start (bp)': t.start,
        'End (bp)': t.end,
        'Reads': t.reads,
        'BRD (× mean nuclear bin)': t.fold.round(1),
        'Class': t.func.map(CLASS),
        'Annotation': t.label.str.replace('5S rDNA array', '5S rDNA'),
        'Evidence': [evidence(r) for r in t.itertuples()],
        'Megablast (core_nt)': [megablast(r) for r in t.itertuples()],
    })
    tab.to_csv(out.rsplit('.', 1)[0] + '.tsv', sep='\t', index=False)

    wb = Workbook()
    ws = wb.active
    ws.title = 'Table S1'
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
    ws.row_dimensions[n].height = 75
    widths = [15, 6, 15, 13, 11, 11, 9, 11, 19, 34, 60, 70]
    for i, w in enumerate(widths, 1):
        ws.column_dimensions[get_column_letter(i)].width = w
    for row in ws.iter_rows(min_row=3, max_row=n - 2):
        for c in row:
            c.alignment = Alignment(vertical='top', wrap_text=c.column >= 10)
    ws.freeze_panes = 'D3'
    wb.save(out)
    print(tab.groupby(['Species', 'Class'], sort=False).size().unstack(fill_value=0))
    print('->', out, len(tab), 'rows')


if __name__ == '__main__':
    main()
