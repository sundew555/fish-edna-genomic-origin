#!/usr/bin/env python3
"""Table S6 of the Molecular Ecology version (Excel): bin-free check of the annotation of the dense nuclear regions
(Text S5; scripts in annot_v2/).

(a) coverage peaks against the bins denser than the mitogenome: reads recovered, purity, agreement of classes
(b) read shares by class in the bins denser than the mitogenome: bins as first annotated, bins after the
    corrections of (e), peaks over the same regions
(c) 45S rDNA counted on a feature library: depth by segment, relative to the mitogenome, copies per haploid genome
(d) reference-free clustering: two replicate samples of 10^6 fish reads
(e) bins whose class was corrected
usage: make_table_s6.py ANNOT_V2_DIR SUMMARY_FIRST.tsv SUMMARY_CORRECTED.tsv REVISIONS.tsv OUT.xlsx
  SUMMARY_*: read shares by class of the bins denser than the mitogenome (fig_above_mito_classes.py) before and
  after the corrections; REVISIONS: the corrected bins (input of apply_bin_revisions.py)
"""
import sys

import pandas as pd
from openpyxl.styles import Alignment, Font

NAME = {'CC': 'Common carp', 'CI': 'Grass carp', 'MP': 'Black carp', 'JY': 'Crucian carp', 'PP': 'Rosy bitterling'}
CODES = list(NAME)
CLS = [('rDNA45', '45S rDNA'), ('rDNA5S', '5S rDNA'), ('satellite', 'Satellite DNA'), ('smallRNA', 'tRNA / snRNA gene'),
       ('TE', 'Transposable element'), ('protein', 'Protein-coding gene'), ('repeat_unclassified', 'Unclassified repeat'),
       ('none', 'No annotation')]


def shares(f):
    t = pd.read_csv(f, sep='\t', header=[0, 1], index_col=0)
    return t['read_share_pct']


def main():
    a, first, corrected, revisions, out = sys.argv[1:6]
    sheets = {}
    # (a)
    rec = pd.read_csv(f'{a}/stage1/stage1_recovery.tsv', sep='\t').set_index('sample')
    rows = []
    for c in CODES:
        s = pd.read_csv(f'{a}/stage2/{c}/summary.tsv', sep='\t').iloc[0]
        r = rec.loc[c]
        rows.append({'Species': NAME[c], 'Bins >= 50x mean nuclear bin': int(r.hotspot_bins),
                     'Reads in these bins': int(r.reads_in_hotspot_bins), 'Of which in peaks': int(r.of_which_in_kept_peaks),
                     'Recovery': round(r.recovery, 3), 'Peaks (T = 50)': int(s.kept_peaks),
                     'Mean purity, read-weighted': round(s.purity_mean_readweighted, 3),
                     'Reads in unannotated peaks (share)': round(s.reads_in_unannotated_peaks, 3),
                     'Bins denser than the mitogenome with the same class as their peak (share, before correction)':
                         round(s.bin_class_agreement, 3)})
    sheets['a_peaks'] = (pd.DataFrame(rows), 'Table S6a. Coverage peaks (T = 50 times the mean nuclear per-base coverage) '
                         'against the 1-kb bins. Purity: share of the reads of a peak in its majority class.')
    # (b)
    old, new = shares(first), shares(corrected)
    pk = pd.read_csv(f'{a}/stage2/D_same_regions_stage2.tsv', sep='\t')
    rows = []
    for c in CODES:
        for k, lab in CLS:
            v = [float(old.loc[c, k]) if k in old.columns else 0.0, float(new.loc[c, k]) if k in new.columns else 0.0]
            p = pk[(pk['sample'] == c) & (pk['class'] == k)]
            v.append(float(p.stage2.iloc[0]) if len(p) else 0.0)
            if max(v) > 0:
                rows.append({'Species': NAME[c], 'Class': lab, 'Bins, first annotation (%)': round(v[0], 1),
                             'Bins, corrected (%)': round(v[1], 1), 'Peaks over the same regions (%)': round(v[2], 1)})
    sheets['b_class_shares'] = (pd.DataFrame(rows), 'Table S6b. Read shares by class in the nuclear bins denser than the '
                                'mitogenome (Figure 4b) and in the coverage peaks over the same regions.')
    # (c)
    r = pd.read_csv(f'{a}/stage3/stage3_rdna45.tsv', sep='\t')
    r = r[~((r['sample'] == 'CI') & (r.segment == 'IGS'))]
    r = pd.DataFrame({'Species': r['sample'].map(NAME), 'Segment': r.segment, 'Median depth': r.median_depth,
                      'Depth / mitogenome depth': r.x_mito, 'Copies per haploid genome': r.copies_genome_baseline,
                      'Section 3.8, depth / mitogenome': r.manuscript_x_mito, 'Section 3.8, copies': r.manuscript_copies})
    sheets['c_45S_features'] = (r, 'Table S6c. 45S rDNA counted on the feature library (full unit with the intergenic spacer, '
                                'family representatives, mitogenome). Crucian carp and bitterling: first 19.7% and 16.8% of '
                                'the reads. Grass carp IGS omitted (assembly error in the unit).')
    # (d)
    rows = []
    for c in ('CC', 'JY', 'PP'):
        q = pd.read_csv(f'{a}/stage4/{c}/replicate_check.tsv', sep='\t').iloc[0]
        rows.append({'Species': NAME[c], 'Families compared (share >= 1e-4)': int(q.families_compared),
                     'Pearson r, replicate 1 vs 2': round(q.r_rep1_rep2, 3),
                     'Families with share >= 1e-3': int(q.major_families),
                     'Of which within two-fold of the feature-library count': int(q.within_2fold_of_stage3)})
    sheets['d_clusters'] = (pd.DataFrame(rows), 'Table S6d. Reference-free graph clustering of 10^6 fish reads per '
                            'replicate sample (mmseqs2, >= 90% identity over >= 55% of the shorter read; Louvain communities).')
    # (e)
    e = pd.read_csv(revisions, sep='\t', dtype=str, keep_default_na=False)
    lab = dict(CLS)
    e = pd.DataFrame({'Species': e['sample'].map(NAME), 'Bin': e.bin, 'First class': e.old_func.map(lab),
                      'Corrected class': e.new_func.map(lab), 'Label': e.new_label,
                      'Evidence': e.new_evidence.str.replace(r'[;,]? ?annot_v2 stage 2$', '', regex=True)})
    sheets['e_corrected_bins'] = (e, 'Table S6e. Bins denser than the mitogenome whose class was corrected. '
                                  'Bin: chromosome_bin number (1-kb bins numbered from 1).')
    with pd.ExcelWriter(out, engine='openpyxl') as xw:
        for name, (df, title) in sheets.items():
            df.to_csv(out.rsplit('.', 1)[0] + f'_{name}.tsv', sep='\t', index=False)
            df.to_excel(xw, sheet_name=name, index=False, startrow=2)
            ws = xw.sheets[name]
            ws['A1'] = title; ws['A1'].font = Font(bold=True)
            for cell in ws[3]:
                cell.font = Font(bold=True); cell.alignment = Alignment(wrap_text=True, vertical='top')
            for i, col in enumerate(df.columns, start=1):
                w = max([len(str(col)) * 0.6] + [len(str(x)) for x in df[col]] + [8])
                ws.column_dimensions[ws.cell(3, i).column_letter].width = min(w + 2, 60)
    print('->', out)


if __name__ == '__main__':
    main()
