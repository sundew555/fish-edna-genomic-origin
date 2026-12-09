#!/usr/bin/env python3
"""Functional class and short label for each top-30 bin (Figure 3), from homology evidence.

Evidence (made by annotate_top_bins.sh, in $EDNA_DATA/hotspots/function):
  gff_overlap.tsv        reference gene models overlapping the bin (gene / pseudogene rows)
  rm/query.fa.out        RepeatMasker, curated Dfam families of Cyprinidae ancestors (rRNA, snRNA, tRNA)
  rm_full/query.fa.out   RepeatMasker, all Dfam families of Cyprinidae + zebrafish (TEs, satellites)
  trf.txt                Tandem Repeats Finder
  rfam.tbl               Infernal cmscan vs Rfam (clan-resolved)
  diamond.tsv            DIAMOND blastx vs Swiss-Prot
plus the megablast vs core_nt table (fig3_annotation.tsv) and the mitochondrial gene tables.

Classes are assigned in this order (the first that applies):
  mito       bin on the mitogenome; label = genes overlapping >= 100 bp
  rDNA45     18S, 5.8S or 28S rRNA gene in the bin (gene model, Rfam or curated Dfam); without such a gene,
             a 45S rDNA megablast hit or a position within 20 kb of an annotated 45S rRNA gene marks the
             bin as rDNA spacer (IGS/ETS/ITS); a bin elsewhere that shares >= 300 bp with the spacer bins of
             the 45S rDNA arrays (carp B13, bitterling chr10; blastn, E <= 1e-5) is 'spacer-like'
  rDNA5S     5S rRNA genes (gene model, Rfam or curated Dfam) or the 5S-repeat Dfam family DR000126415
  satellite  tandem repeat with period >= 100 bp covering >= 500 bp
  smallRNA   tRNA or snRNA genes (gene model, Rfam or curated Dfam)
  TE         transposable element (Dfam) covering >= 300 bp
  protein    protein-coding homology (Swiss-Prot, E <= 1e-5)
  none       none of the above
Uncurated Dfam families (DR...) are used only for TEs and satellites, never to override rRNA evidence:
several of them are consensus sequences of 5S rDNA or satellite arrays with automatic TE labels.

usage: top_bins_function.py top30_bins.tsv fig3_annotation.tsv FUNCTION_DIR OUT.tsv
       (pass '-' for fig3_annotation.tsv when no megablast table exists for the bin set)
       SPACER_REF=bins.fa adds the bins of the 45S rDNA arrays (headers CC|B13_binN, PP|10_binN) as the
       reference of the 'spacer-like' rule when the bin set does not contain them
"""
import os
import re
import subprocess
import sys
import tempfile
from collections import defaultdict

import pandas as pd

DATA = os.environ.get('EDNA_DATA', os.path.expanduser('~/work/edna_revision_2612/figdata'))
NEAR_45S = 20000
SAT_PERIOD, SAT_SPAN, TE_BP = 100, 500, 300
FIVE_S_SAT = 'DR000126415'
TE_CLASS = re.compile(r'^(DNA|LINE|SINE|LTR|RC|PLE|Retroposon)')
ARRAY_45S = ('CC|B13_', 'PP|10_')       # the 45S rDNA arrays of the assemblies (gene models + Rfam)
AA = dict(A='Ala', R='Arg', N='Asn', D='Asp', C='Cys', Q='Gln', E='Glu', G='Gly', H='His', I='Ile', L='Leu', K='Lys',
          M='Met', F='Phe', P='Pro', S='Ser', T='Thr', W='Trp', Y='Tyr', V='Val')
TE_NAME = {'DNA': 'DNA transposon', 'LTR': 'LTR retrotransposon', 'LINE': 'LINE', 'SINE': 'SINE', 'RC': 'Helitron',
           'PLE': 'Penelope'}
MITO_SHORT = {'12S rRNA': '12S', '16S rRNA': '16S', 'D-loop': 'control region'}


def key(q):
    s, b = q.split('|')[:2]
    return s, b


def read_rm(path):
    rows = []
    with open(path) as fh:
        for line in list(fh)[3:]:
            f = line.split()
            if len(f) < 11:
                continue
            rows.append(dict(q=f[4], qs=int(f[5]), qe=int(f[6]), name=f[9], cls=f[10]))
    d = pd.DataFrame(rows)
    d['sample'], d['bin'] = zip(*d.q.map(key))
    d['bp'] = d.qe - d.qs + 1
    return d


def read_trf(path):
    rows, q = [], None
    with open(path) as fh:
        for line in fh:
            if line.startswith('@'):
                q = line[1:].strip()
                continue
            f = line.split()
            rows.append(dict(q=q, s=int(f[0]), e=int(f[1]), period=int(f[2]), copies=float(f[3])))
    d = pd.DataFrame(rows)
    d['sample'], d['bin'] = zip(*d.q.map(key))
    d['span'] = d.e - d.s + 1
    return d


def read_rfam(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            f = line.split()
            if f[19] not in ('*', '^'):          # overlapping lower-scoring hits removed by --oclan
                continue
            rows.append(dict(q=f[3], family=f[1], evalue=float(f[17])))
    d = pd.DataFrame(rows, columns=['q', 'family', 'evalue'])
    if len(d):
        d['sample'], d['bin'] = zip(*d.q.map(key))
    return d


def read_diamond(path):
    cols = ['q', 'sseqid', 'pident', 'length', 'qs', 'qe', 'evalue', 'bitscore', 'stitle']
    d = pd.read_csv(path, sep='\t', header=None, names=cols) if os.path.getsize(path) else pd.DataFrame(columns=cols)
    if len(d):
        d['sample'], d['bin'] = zip(*d.q.map(key))
        d['protein'] = d.stitle.str.replace(r'^\S+\s+', '', regex=True).str.replace(r'\s+OS=.*', '', regex=True)
        d['species'] = d.stitle.str.extract(r'OS=(.+?) OX=')[0]
    return d


def spacer_like(fdir, top):
    """Nuclear bins that share sequence with the 45S rDNA spacer bins of common carp B13 (blastn)."""
    seqs, cur = {}, None
    for line in open(f'{fdir}/query.fa'):
        if line.startswith('>'):
            cur = line[1:].strip()
            seqs[cur] = ''
        else:
            seqs[cur] += line.strip()
    extra = os.environ.get('SPACER_REF')      # bins of the two arrays, for bin sets that do not contain them
    if extra:
        for line in open(extra):
            if line.startswith('>'):
                cur = line[1:].strip()
                seqs[cur] = ''
            else:
                seqs[cur] += line.strip()
    ref = [q for q in seqs if q.startswith(ARRAY_45S)]
    other = [q for q in seqs if not q.startswith(ARRAY_45S)]
    if not ref or not other:
        return {}
    with tempfile.TemporaryDirectory() as tmp:
        open(f'{tmp}/r.fa', 'w').write(''.join(f'>{q}\n{seqs[q]}\n' for q in ref))
        open(f'{tmp}/q.fa', 'w').write(''.join(f'>{q}\n{seqs[q]}\n' for q in other))
        out = subprocess.run(['blastn', '-query', f'{tmp}/q.fa', '-subject', f'{tmp}/r.fa', '-evalue', '1e-5',
                              '-outfmt', '6 qseqid sseqid pident length evalue'], capture_output=True, text=True,
                             check=True).stdout
    hits = defaultdict(list)
    for line in out.splitlines():
        q, s, pid, ln, ev = line.split('\t')
        hits[key(q)].append((int(ln), float(pid), s))
    return {k: max(v) for k, v in hits.items() if max(v)[0] >= 300}


def mito_label(code, start, end):
    g = pd.read_csv(f'{DATA}/mito_genes/{code}.tsv', sep='\t')
    g['ov'] = g.apply(lambda r: min(r.end, end) - max(r.start - 1, start), axis=1)
    g = g[g.ov >= 100].sort_values('start')
    main = g[g.gene_type != 'tRNA']
    names = [MITO_SHORT.get(n, n) for n in (main if len(main) else g).gene]
    return '/'.join(dict.fromkeys(names))


def te_name(cls):
    top, _, sub = cls.partition('/')
    sub = sub.split('-')[0]
    if sub == 'tRNA':
        return 'tRNA-derived SINE'
    name = TE_NAME.get(top, top)
    return f'{name} {sub}' if sub and sub != name else name


def small_rna_label(gff_names, rm_names, rfam_names):
    aa = set()
    for n in gff_names + rm_names:
        m = re.match(r'trna([a-z])-', n) or re.match(r'tRNA-(\w{3})', n)
        if m:
            aa.add(AA[m.group(1).upper()] if len(m.group(1)) == 1 else m.group(1))
        m = re.match(r'transfer RNA ([a-z ]+?) \(', n)
        if m:
            aa.add({'aspartic acid': 'Asp', 'glutamic acid': 'Glu', 'asparagine': 'Asn', 'glutamine': 'Gln',
                    'tryptophan': 'Trp', 'isoleucine': 'Ile'}.get(m.group(1), m.group(1)[:3].capitalize()))
    sn = sorted({m.group(1) for n in gff_names + rm_names + rfam_names for m in [re.match(r'(U\d+)', n)] if m})
    parts = []
    if aa:
        parts.append(f'tRNA gene{"s" if len(aa) > 1 else ""} ({", ".join(sorted(aa))})')
    if sn:
        parts.append(f'{"/".join(sn)} snRNA gene{"s" if len(sn) > 1 else ""}')
    return '; '.join(parts) or 'small RNA gene'


def rrna_genes(names):
    found = []
    for pat, lab in ((r'18S|SSU', '18S'), (r'5[._]8S', '5.8S'), (r'28S|LSU', '28S')):
        if any(re.search(pat, n) for n in names):
            found.append(lab)
    return found


def main():
    top_file, ann_file, fdir, out = sys.argv[1:5]
    top = pd.read_csv(top_file, sep='\t')
    if ann_file == '-':
        top['blast_class'], top['stitle'] = 'NA', None
    else:
        ann = pd.read_csv(ann_file, sep='\t')[['sample', 'bin', 'class', 'stitle']].rename(
            columns={'class': 'blast_class'})
        top = top.merge(ann, on=['sample', 'bin'], how='left')
    gff = pd.read_csv(f'{fdir}/gff_overlap.tsv', sep='\t').fillna('')
    rmc = read_rm(f'{fdir}/rm/query.fa.out')
    rmf = read_rm(f'{fdir}/rm_full/query.fa.out')
    trf = read_trf(f'{fdir}/trf.txt')
    rfam = read_rfam(f'{fdir}/rfam.tbl')
    dmd = read_diamond(f'{fdir}/diamond.tsv')
    spacer = spacer_like(fdir, top)
    # gene products of RefSeq rRNA / snRNA models (gene rows of the carp GFF carry no description)
    gff['what'] = gff.desc.where(gff.desc != '', gff.name)

    # 45S rRNA genes annotated in the reference, for the 'near a 45S gene' rule
    g45 = gff[(gff.biotype == 'rRNA') & gff.what.str.contains(r'18S|28S|5[._]8S|LOC122139(?:509|518|519)')]
    near45 = defaultdict(list)
    for r in g45.itertuples():
        near45[(r.sample, r.bin.split('_bin')[0])].append((r.gstart, r.gend))

    rows = []
    for r in top.itertuples():
        k = (r.sample, r.bin)
        ev = []
        if r.type == 'mito':
            rows.append(dict(sample=r.sample, bin=r.bin, func='mito', label=mito_label(r.sample, r.start, r.end),
                             evidence='mitogenome gene annotation'))
            continue
        g = gff[(gff['sample'] == r.sample) & (gff.bin == r.bin)]
        c = rmc[(rmc['sample'] == r.sample) & (rmc.bin == r.bin)]
        f = rmf[(rmf['sample'] == r.sample) & (rmf.bin == r.bin)]
        t = trf[(trf['sample'] == r.sample) & (trf.bin == r.bin)]
        rf = rfam[(rfam['sample'] == r.sample) & (rfam.bin == r.bin)] if len(rfam) else rfam
        dm = dmd[(dmd['sample'] == r.sample) & (dmd.bin == r.bin)] if len(dmd) else dmd
        title = r.stitle if isinstance(r.stitle, str) else ''

        rr45 = rrna_genes(list(g[g.biotype == 'rRNA'].what.str.replace('LOC122139509', '5.8S')
                               .str.replace('LOC122139518', '18S').str.replace('LOC122139519', '28S'))
                          + list(c[c.cls == 'rRNA'].name) + list(rf.family))
        has5s = (g.what.str.contains('5S ribosomal|5S_rRNA').any() or c.name.eq('5S').any()
                 or rf.family.eq('5S_rRNA').any() or f.name.eq(FIVE_S_SAT).any())
        chrom = r.bin.split('_bin')[0]
        near = any(s - NEAR_45S < r.end and e + NEAR_45S > r.start for s, e in near45.get((r.sample, chrom), []))
        sat = t[(t.period >= SAT_PERIOD) & (t.span >= SAT_SPAN)].sort_values('span', ascending=False)
        te = f[f.cls.str.match(TE_CLASS)].groupby('cls').bp.sum().sort_values(ascending=False)
        sm_gff = list(g[g.biotype.isin(['tRNA', 'snRNA'])].name) + list(g[g.biotype.isin(['tRNA', 'snRNA'])].desc)
        sm_rm = list(c[c.cls.isin(['tRNA', 'snRNA'])].name)
        sm_rf = list(rf[rf.family.str.contains(r'^tRNA|^U\d|snRNA', regex=True)].family)
        small = sm_gff + sm_rm + sm_rf
        blast45 = r.blast_class in ('rRNA', 'rDNA_like') and not has5s and re.search(r'18S|28S|5\.8S|spacer|^$', title)
        te_note = f'; {te_name(te.index[0])}' if len(te) and te.iloc[0] >= TE_BP else ''

        if rr45:
            func, label = 'rDNA45', '45S rDNA: ' + ', '.join(rr45)
            ev.append('rRNA genes: ' + ','.join(rr45))
        elif has5s:
            func, label = 'rDNA5S', '5S rDNA array'
            unit = t[(t.period >= 150) & (t.period <= 600)].sort_values('span', ascending=False)
            ev.append('5S rRNA genes / Dfam ' + FIVE_S_SAT + (f'; repeat unit {unit.period.iloc[0]} bp' if len(unit) else ''))
        elif near or (blast45 and r.blast_class == 'rRNA'):
            func, label = 'rDNA45', '45S rDNA: spacer'
            ev.append(f'within {NEAR_45S // 1000} kb of annotated 45S rRNA genes' if near else 'megablast: ' + title[:80])
        elif k in spacer:
            ln, pid, s = spacer[k]
            func, label = 'rDNA45', '45S rDNA spacer-like' + te_note
            ev.append(f'blastn to rDNA spacer bin {s}: {pid:.0f}% over {ln} bp')
        elif len(sat):
            func, label = 'satellite', f'satellite DNA ({sat.period.iloc[0]}-bp unit)'
            ev.append(f'TRF period {sat.period.iloc[0]}, {sat.copies.iloc[0]} copies')
        elif small:
            func, label = 'smallRNA', small_rna_label(sm_gff, sm_rm, sm_rf) + te_note
            ev.append('small RNA genes: ' + ', '.join(dict.fromkeys(small)))
        elif te_note:
            func, label = 'TE', te_name(te.index[0])
            ev.append(f'Dfam: {te.index[0]} {te.iloc[0]} bp')
        elif len(dm):
            b = dm.sort_values('bitscore', ascending=False).iloc[0]
            func, label = 'protein', b.protein
            ev.append(f'Swiss-Prot {b.sseqid} ({b.species}), E={b.evalue:.1g}')
        else:
            func, label = 'none', 'no annotation'
        # secondary evidence kept for the table
        if len(te) and func != 'TE':
            ev.append('Dfam TE: ' + ', '.join(f'{i} {v}bp' for i, v in te.items()))
        if len(dm) and func != 'protein':
            b = dm.sort_values('bitscore', ascending=False).iloc[0]
            ev.append(f'Swiss-Prot: {b.protein} ({b.species}, E={b.evalue:.1g})')
        if len(sat) and func != 'satellite':
            ev.append(f'tandem repeat period {sat.period.iloc[0]}')
        rows.append(dict(sample=r.sample, bin=r.bin, func=func, label=label, evidence='; '.join(ev)))
    res = top[['sample', 'rank', 'bin', 'id', 'start', 'end', 'label', 'type', 'reads', 'blast_class']].rename(
        columns={'label': 'chrom'}).merge(pd.DataFrame(rows), on=['sample', 'bin'])
    res.to_csv(out, sep='\t', index=False)
    pd.set_option('display.width', 250)
    pd.set_option('display.max_colwidth', 120)
    pd.set_option('display.max_rows', 200)
    print(res.groupby(['sample', 'func']).size().unstack(fill_value=0))
    print(res[['sample', 'bin', 'func', 'label', 'evidence']].to_string())


if __name__ == '__main__':
    main()
