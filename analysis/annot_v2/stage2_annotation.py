#!/usr/bin/env python3
"""Stage 2: annotation of the stage 1 peaks with a species-specific repeat library and full 45S rDNA units.

Evidence kept from stage 1 (PEAK_DIR/features.tsv): barrnap, tRNAscan-SE, TRF, RepeatMasker with the Dfam
consensus libraries of Cyprinidae and Danio. Added here:
  - RepeatMasker with the species' RepeatModeler library. RepeatModeler labels are checked against the
    stronger evidence by the class priority: a family hit is used only where no rRNA, tRNA or tandem-array
    call exists. Families labelled Unknown are kept as their own class ('repeat_unclassified').
  - blastn against full 45S rDNA units (18S to the next 18S, intergenic spacer included) of the five species,
    so the spacer is annotated by sequence and not by the +-20 kb context rule of stage 1 (dropped here).
Classes and purity as in stage 1: one class per base by priority, each peak assigned the class carrying most
of its aligned bases; purity = that share.

Outputs in OUT_DIR/<code>/: features.tsv (all evidence), class_intervals.tsv, peak_annotation.tsv (one row per
peak: class, purity, shares by class, evidence summary), bin_vs_peak.tsv, summary.tsv.
usage: stage2_annotation.py CODE PEAK_DIR SPECIES_LIB.fa FULL_UNITS.fa ABOVE_MITO_FUNCTION.tsv OUT_DIR [THREADS]
"""
import os
import re
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import peak_annotation as pa  # noqa: E402

PRIORITY = ['rDNA45', 'rDNA5S', 'smallRNA_array', 'satellite', 'smallRNA', 'TE', 'repeat_unclassified', 'simple']
FINAL = {'rDNA45': 'rDNA45', 'rDNA5S': 'rDNA5S', 'smallRNA_array': 'smallRNA', 'satellite': 'satellite',
         'smallRNA': 'smallRNA', 'TE': 'TE', 'repeat_unclassified': 'repeat_unclassified', 'simple': 'simple'}
CLASSES = ['rDNA45', 'rDNA5S', 'satellite', 'smallRNA', 'TE', 'repeat_unclassified', 'simple']


def rm_class(name, rc):
    if rc.startswith('rRNA'):
        return 'rDNA5S' if '5S' in name else 'rDNA45'
    if rc.startswith(('tRNA', 'snRNA', 'scRNA', 'srpRNA')):
        return 'smallRNA'
    if rc.startswith('Satellite'):
        return 'satellite'
    if pa.TE_RE.match(rc):
        return 'TE'
    if rc.startswith(('Simple_repeat', 'Low_complexity')):
        return 'simple'
    if rc.startswith('Unknown'):
        return 'repeat_unclassified'
    return None


SMALLRNA_RE = re.compile(r'^(U\d|U\d+atac|U11|U12|U7|tRNA|tRNA-Sec|7SK|Metazoa_SRP|SRP|Y_RNA|Vault|RNaseP_nuc|RNase_MRP)', re.I)


def rfam_class(name):
    """Rfam family -> class; snoRNA, miRNA and other families are kept as evidence only (no class)"""
    if name.startswith('5S_rRNA'):
        return 'rDNA5S'
    if name.startswith(('5_8S_rRNA', 'SSU_rRNA', 'LSU_rRNA')):
        return 'rDNA45'
    if SMALLRNA_RE.match(name):
        return 'smallRNA'
    return None


def contexts(ft):
    """stage 1 context rules without the 45S +-20 kb rule: 5S tandem arrays and tRNA/snRNA tandem arrays"""
    extra = []
    s5, sr = ft[ft['class'] == 'rDNA5S'], ft[ft['class'] == 'smallRNA']
    for r in ft[ft.evidence.str.startswith('TRF:period')].itertuples():
        per = int(re.search(r'period(\d+)', r.evidence).group(1))
        if per < 100:
            continue
        inside = lambda f: ((f.id == r.id) & (f.start >= r.start) & (f.end <= r.end)).sum()
        if 150 <= per <= 400 and inside(s5) >= 2:
            extra.append((r.id, r.start, r.end, 'rDNA5S', f'context:5S tandem array period {per}'))
        elif inside(sr) >= 2:
            extra.append((r.id, r.start, r.end, 'smallRNA_array', f'context:tRNA/snRNA tandem array period {per}'))
    ft = pd.concat([ft, pd.DataFrame(extra, columns=ft.columns)], ignore_index=True)
    taken = pd.DataFrame(columns=['id', 'start', 'end'])
    rows = []
    for cls in PRIORITY:
        f = ft[ft['class'] == cls][['id', 'start', 'end']]
        if f.empty:
            continue
        f = pa.subtract(pa.merge_iv(f, 1), taken)
        f['class'] = cls
        rows.append(f)
        taken = pa.merge_iv(pd.concat([taken, f[['id', 'start', 'end']]]), 1)
    return pd.concat(rows, ignore_index=True)


def main():
    code, pdir, lib, units, above_file, out = sys.argv[1:7]
    threads = sys.argv[7] if len(sys.argv) > 7 else '8'
    d = f'{out}/{code}'
    a = f'{d}/annot'
    os.makedirs(a, exist_ok=True)
    fa = f'{pdir}/annot/loci.fa'
    bam = f'{pdir}/windows.bam'
    old = pd.read_csv(f'{pdir}/features.tsv', sep='\t')
    old = old[~old.evidence.str.startswith('blastn45S')]               # replaced by the full units below
    feats = []
    # RepeatMasker with the species library
    f = f'{a}/loci.fa.out'
    if not pa.done(f):
        os.symlink(os.path.abspath(fa), f'{a}/loci.fa') if not os.path.exists(f'{a}/loci.fa') else None
        pa.sh([pa.RM, '-lib', lib, '-pa', str(max(1, int(threads) // 4)), '-no_is', '-dir', a, f'{a}/loci.fa'], capture_output=True)
    for line in open(f):
        x = line.split()
        if len(x) < 11 or not x[0].isdigit():
            continue
        cls = rm_class(x[9], x[10])
        if cls:
            feats.append((*pa.seq_to_genome(x[4], int(x[5]), int(x[6])), cls, f'RMsp:{x[9]}#{x[10]}'))
    # blastn against the full 45S units
    db = f'{out}/full_units'
    if not pa.done(db + '.ndb'):
        pa.sh([pa.MAKEDB, '-in', units, '-dbtype', 'nucl', '-out', db], capture_output=True)
    f = f'{a}/blast45Sfull.tsv'
    if not pa.done(f):
        pa.sh([pa.BLASTN, '-query', fa, '-db', db, '-evalue', '1e-10', '-num_threads', threads, '-max_target_seqs', '5',
               '-outfmt', '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore', '-out', f + '.tmp'])
        os.replace(f + '.tmp', f)
    if os.path.getsize(f):
        b = pd.read_csv(f, sep='\t', header=None, names=['q', 's', 'pident', 'len', 'qs', 'qe', 'ss', 'se', 'ev', 'bit'])
        for r in b[b.len >= 100].itertuples():
            feats.append((*pa.seq_to_genome(r.q, r.qs, r.qe), 'rDNA45', f'blastn45Sfull:{r.s}:{min(r.ss, r.se)}-{max(r.ss, r.se)}:{r.pident:.0f}%'))
    # Rfam (cmscan, stage2_rfam.sh); hits that lost the clan competition (olp '=') are skipped
    f = f'{a}/rfam.tblout'
    for line in open(f):
        if line.startswith('#'):
            continue
        x = line.split()
        if len(x) < 20 or x[19] == '=':
            continue
        cls = rfam_class(x[1]) or 'ncRNA_other'          # not in PRIORITY: listed as evidence, assigns no class
        if cls:
            feats.append((*pa.seq_to_genome(x[3], int(x[9]), int(x[10])), cls, f'Rfam:{x[1]}'))
    ft = pd.concat([old, pd.DataFrame(feats, columns=old.columns)], ignore_index=True)
    pa.save(ft, f'{d}/features.tsv')

    ex = contexts(ft)
    pa.save(ex, f'{d}/class_intervals.tsv')
    kept = pd.read_csv(f'{pdir}/peaks_counted.tsv', sep='\t')
    kept = kept[kept.kept].copy()
    kb = kept[['id', 'start', 'end', 'peak']].rename(columns={'peak': 'name'})
    kb.to_csv(f'{d}/_k.bed', sep='\t', header=False, index=False)
    rows = []
    for cls in PRIORITY:
        f = ex[ex['class'] == cls][['id', 'start', 'end']]
        if f.empty:
            continue
        f.to_csv(f'{d}/_f.bed', sep='\t', header=False, index=False)
        x = pa.sh(f'{pa.BEDTOOLS} intersect -a {d}/_k.bed -b {d}/_f.bed', shell=True, capture_output=True, text=True).stdout
        if x.strip():
            iv = pd.read_csv(pa.StringIO(x), sep='\t', header=None, names=['id', 'start', 'end', 'name'])
            rows += [(n, cls, v) for n, v in pa.bedcov(iv, bam).groupby('name').depth_sum.sum().items()]
    for f in ('_k.bed', '_f.bed'):
        os.remove(f'{d}/{f}')
    p = kept.set_index('peak')
    share = pd.DataFrame(rows, columns=['peak', 'class', 'depth']).pivot_table(index='peak', columns='class', values='depth', aggfunc='sum') \
        .reindex(index=p.index, columns=PRIORITY).fillna(0).div(p.depth_sum, axis=0).clip(upper=1)
    grouped = pd.DataFrame({c: share[[k for k in PRIORITY if FINAL[k] == c]].sum(axis=1) for c in CLASSES})
    main_cls = grouped.drop(columns='simple').idxmax(axis=1)
    purity = grouped.drop(columns='simple').max(axis=1)
    st1 = pd.read_csv(f'{pdir}/peak_purity.tsv', sep='\t').set_index('peak')
    o = p[['id', 'chrom', 'start', 'end', 'length', 'reads', 'mean_fold', 'mean_vs_mito']].copy()
    o['class'] = np.where(purity > 0, main_cls, 'none')
    o['purity'] = purity
    o['annotated_share'] = grouped.drop(columns='simple').sum(axis=1).clip(upper=1)
    for c in CLASSES:
        o[f'share_{c}'] = grouped[c]
    o['stage1_class'] = st1['class'].reindex(o.index)
    o['stage1_purity'] = st1['purity'].reindex(o.index)
    o['locus'] = st1['locus'].reindex(o.index)
    # evidence summary: the top evidence strings overlapping each peak
    ev = []
    for r in o.itertuples():
        m = ft[(ft.id == r.id) & (ft.end > r.start) & (ft.start < r.end)]
        ev.append('; '.join(m.evidence.str.replace(r':\d+-\d+.*$', '', regex=True).value_counts().index[:4]))
    o['evidence'] = ev
    pa.save(o.reset_index().round(4), f'{d}/peak_annotation.tsv')

    # comparison with the bin labels
    ab = pd.read_csv(above_file, sep='\t')
    ab = ab[ab['sample'] == code]
    out = o.reset_index()
    cr = []
    for b in ab.itertuples():
        m = out[(out.id == b.id) & (out.end > b.start) & (out.start < b.end)]
        if m.empty:
            cr.append((b.bin, b.func, '', np.nan, 0)); continue
        ov = np.minimum(m.end, b.end) - np.maximum(m.start, b.start)
        w = m.reads * ov / m.length
        cr.append((b.bin, b.func, w.groupby(m['class']).sum().idxmax(), float((m.purity * w).sum() / w.sum()), len(m)))
    cmp_ = pd.DataFrame(cr, columns=['bin', 'old_class', 'peak_class', 'purity_w', 'n_peaks'])
    pa.save(cmp_, f'{d}/bin_vs_peak.tsv')
    w = out.reads
    summ = {'sample': code, 'kept_peaks': len(out),
            'purity_mean_readweighted': float(np.average(out.purity, weights=w)),
            'reads_in_peaks_purity_ge_0.5': float(w[out.purity >= 0.5].sum() / w.sum()),
            'reads_in_unannotated_peaks': float(w[out['class'] == 'none'].sum() / w.sum()),
            'bin_class_agreement': float((cmp_.old_class == cmp_.peak_class)[cmp_.n_peaks > 0].mean()) if len(cmp_) else np.nan,
            'peaks_changed_vs_stage1': int((out['class'] != out.stage1_class).sum())}
    for c in CLASSES + ['none']:
        summ[f'reads_{c}'] = float(w[out['class'] == c].sum() / w.sum())
    # same-region read shares: peaks overlapping a manuscript bin denser than the mitogenome
    sel = np.zeros(len(out), bool)
    for b in ab.itertuples():
        sel |= ((out.id == b.id) & (out.end > b.start) & (out.start < b.end)).to_numpy()
    am = out[sel]
    for c in CLASSES + ['none']:
        summ[f'same_region_{c}'] = float(am.reads[am['class'] == c].sum() / am.reads.sum()) if len(am) else np.nan
    pa.save(pd.DataFrame([summ]).round(4), f'{d}/summary.tsv')
    print(pd.DataFrame([summ]).round(3).T.to_string(header=False))


if __name__ == '__main__':
    main()
