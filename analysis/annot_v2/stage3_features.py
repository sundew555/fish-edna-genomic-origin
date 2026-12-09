#!/usr/bin/env python3
"""Stage 3: count reads per sequence family on a small feature library.

build   one library per species:
          45S rDNA   the species' full unit (18S to the next 18S, IGS included; crucian carp: genes only)
          families   representative loci of each class from the stage 2 peak annotation: loci of the class
                     (purity >= 0.5) ranked by reads until 95 % of the class' reads are covered, deduplicated
                     with cd-hit-est (80 % identity over 80 % of the shorter sequence); the longest of a group
                     is kept and stands for the family
          mitogenome the reference mitogenome
          baseline   NBASE fragments of BASELEN bp from bins with ordinary read counts (0.5-1.5 x the median
                     nuclear bin, no bin above 3 x the median within the fragment), repeats masked to N with
                     RepeatMasker (species library + Dfam), so only their unique sequence draws reads
map     bowtie2 (paper settings, end to end) of the trimmed reads of each chunk to the library; mapped reads kept
summary per family: reads, aligned bases, mean depth over unmasked bases, depth relative to the mitogenome and
        to the baseline (= copies per haploid genome); 45S by segment (18S, ITS-5.8S, 28S, IGS); CV of the
        baseline fragments; reads per class against the stage 2 peak reads of the same class, scaled to the
        share of read pairs used; and the leakage check: where the reads assigned to each family align in the
        genome alignment of the same chunk (in a stage 2 peak of the same class / elsewhere / not aligned)

usage: stage3_features.py build   CODE REF.fa BIN_COUNTS.tsv.gz STAGE2_DIR PEAK_DIR FULL_UNITS.fa SPECIES_LIB.fa OUT_DIR
       stage3_features.py map     CODE CLEAN_DIR OUT_DIR THREADS
       stage3_features.py summary CODE OUT_DIR STAGE2_DIR PEAK_DIR GENOME_BAM_OF_FIRST_CHUNK USED_FRACTION
"""
import glob
import os
import re
import subprocess
import sys
from io import StringIO

import numpy as np
import pandas as pd

ENV = os.path.expanduser('~/miniconda3/envs')
SAMTOOLS = f'{ENV}/edna_remap/bin/samtools'
BOWTIE2, BT2BUILD = f'{ENV}/edna_remap/bin/bowtie2', f'{ENV}/edna_remap/bin/bowtie2-build'
CDHIT = f'{ENV}/repeatmod/bin/cd-hit-est'
RM = f'{ENV}/repeatmasker/bin/RepeatMasker'
BARRNAP = f'{ENV}/barrnap09/bin/barrnap'
NBASE, BASELEN, SEED = 100, 20000, 1
FAMILY_CLASSES = ['rDNA5S', 'satellite', 'smallRNA', 'TE', 'repeat_unclassified']


def sh(cmd, **kw):
    exe = cmd[0] if isinstance(cmd, list) else cmd.split()[0]
    env = dict(os.environ)
    if os.path.isabs(exe):
        env['PATH'] = os.path.dirname(exe) + os.pathsep + env['PATH']
    return subprocess.run(cmd, check=True, env=env, **kw)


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


def write_fa(recs, path):
    with open(path + '.tmp', 'w') as fh:
        for n, s in recs:
            fh.write(f'>{n}\n' + '\n'.join(s[i:i + 80] for i in range(0, len(s), 80)) + '\n')
    os.replace(path + '.tmp', path)


def faidx(ref, regions):
    out = []
    for i in range(0, len(regions), 300):
        out.append(sh([SAMTOOLS, 'faidx', ref] + regions[i:i + 300], capture_output=True, text=True).stdout)
    seqs, name = [], None
    for line in ''.join(out).splitlines():
        if line.startswith('>'):
            seqs.append([line[1:], []])
        else:
            seqs[-1][1].append(line.strip())
    return [(n, ''.join(s)) for n, s in seqs]


def build(code, ref, counts, s2, pdir, units, lib, out):
    d = f'{out}/{code}'
    os.makedirs(d, exist_ok=True)
    if os.path.exists(f'{d}/library.DONE'):
        return
    recs, meta = [], []
    # 45S rDNA unit
    u = read_fa(units)
    key = f'{code}_45Sfull' if f'{code}_45Sfull' in u else f'{code}_45Sgenes'
    recs.append(('rDNA45|unit', u[key])); meta.append(('rDNA45|unit', 'rDNA45', key, len(u[key])))
    # families from the stage 2 peaks
    pk = pd.read_csv(f'{s2}/{code}/peak_annotation.tsv', sep='\t')
    pk = pk[pk.purity >= 0.5]
    cand = []
    for cls in FAMILY_CLASSES:
        x = pk[pk['class'] == cls].groupby('locus').agg(id=('id', 'first'), start=('start', 'min'), end=('end', 'max'),
                                                         reads=('reads', 'sum')).sort_values('reads', ascending=False)
        if x.empty:
            continue
        x = x[(x.reads.cumsum() / x.reads.sum()).shift(fill_value=0) < 0.95]
        for r in x.itertuples():
            cand.append((cls, f'{r.id}:{r.start + 1}-{r.end}', r.reads))
    if cand:
        seqs = dict(faidx(ref, [c[1] for c in cand]))
        cf = f'{d}/families_all.fa'
        write_fa([(f'{c[0]}|{c[1]}', seqs[c[1]]) for c in cand], cf)
        sh([CDHIT, '-i', cf, '-o', f'{d}/families_nr.fa', '-c', '0.8', '-n', '5', '-G', '0', '-aS', '0.8', '-M', '8000', '-T', '4',
            '-d', '0'], capture_output=True)
        for n, s in read_fa(f'{d}/families_nr.fa').items():
            cls = n.split('|')[0]
            nm = f'{cls}|{n.split("|")[1]}'
            recs.append((nm, s)); meta.append((nm, cls, n.split('|')[1], len(s)))
    # mitogenome
    b = pd.read_csv(counts, sep='\t', dtype={'chromosome': str})
    mito = b.loc[b.type == 'mito', 'sequence'].iloc[0]
    ms = faidx(ref, [mito])[0][1]
    recs.append(('mito|genome', ms)); meta.append(('mito|genome', 'mito', mito, len(ms)))
    # baseline fragments
    nuc = b[b.type == 'chromosome'].copy()
    med = nuc.reads[nuc.reads > 0].median() if nuc.reads.median() == 0 else nuc.reads.median()
    k = BASELEN // 1000
    rng = np.random.default_rng(SEED)
    picks = []
    for sid, g in nuc.groupby('sequence', sort=False):
        r = g.reads.to_numpy()
        if len(r) < k + 20:
            continue
        roll_mean = np.convolve(r, np.ones(k) / k, mode='valid')
        roll_max = np.array([r[i:i + k].max() for i in range(0, len(r) - k + 1)])
        ok = np.flatnonzero((roll_mean >= 0.5 * med) & (roll_mean <= 1.5 * med) & (roll_max <= max(3 * med, 3)))
        ok = ok[(ok > 10) & (ok < len(r) - k - 10)]
        if len(ok):
            picks += [(sid, int(g.start.iloc[0]) + 1000 * int(i)) for i in rng.choice(ok, size=min(5, len(ok)), replace=False)]
    sel = [picks[i] for i in rng.choice(len(picks), size=min(NBASE, len(picks)), replace=False)]
    bs = faidx(ref, [f'{s}:{p + 1}-{p + BASELEN}' for s, p in sel])
    bf = f'{d}/baseline.fa'
    write_fa([(f'base|{n}', s) for n, s in bs], bf)
    bd = f'{d}/baseline_rm'
    os.makedirs(bd, exist_ok=True)
    comb = f'{d}/mask_lib.fa'
    with open(comb, 'w') as fh:
        fh.write(open(lib).read())
        fh.write(open(f'{pdir}/../rmlib_cyprinidae_danio.fa').read())
    if not os.path.exists(f'{bd}/baseline.fa.masked'):
        sh([RM, '-lib', comb, '-pa', '4', '-no_is', '-dir', bd, bf], capture_output=True)
    masked = read_fa(f'{bd}/baseline.fa.masked') if os.path.exists(f'{bd}/baseline.fa.masked') else read_fa(bf)
    for n, s in masked.items():
        recs.append((n, s)); meta.append((n, 'baseline', n.split('|')[1], len(s) - s.upper().count('N')))
    write_fa(recs, f'{d}/library.fa')
    pd.DataFrame(meta, columns=['ref', 'class', 'source', 'effective_length']).to_csv(f'{d}/library.tsv', sep='\t', index=False)
    sh([BT2BUILD, '--threads', '8', '-q', f'{d}/library.fa', f'{d}/library'], capture_output=True)
    open(f'{d}/library.DONE', 'w').close()
    print(code, 'library:', pd.DataFrame(meta, columns=['ref', 'class', 'source', 'len']).groupby('class').size().to_dict())


def map_reads(code, clean, out, threads):
    d = f'{out}/{code}'
    for c in sorted(glob.glob(f'{clean}/{code}/*/DONE')):
        cd = os.path.dirname(c)
        name = os.path.basename(cd)
        bam = f'{d}/map_{name}.bam'
        if os.path.exists(bam):
            continue
        cmd = (f'{BOWTIE2} -p {threads} -x {d}/library -1 {cd}/c1.fq.gz -2 {cd}/c2.fq.gz -U {cd}/u1.fq.gz,{cd}/u2.fq.gz '
               f'2> {d}/map_{name}.bowtie2.log | {SAMTOOLS} view -b -F 4 -o {bam}.tmp -')
        sh(cmd, shell=True)
        if 'overall alignment rate' not in open(f'{d}/map_{name}.bowtie2.log').read():
            raise RuntimeError(f'bowtie2 failed for {name}')
        os.replace(bam + '.tmp', bam)
        print(code, name, 'mapped', flush=True)


def aligned_len(cig):
    return sum(int(n) for n, op in re.findall(r'(\d+)([MDN=X])', cig))


def summary(code, out, s2, pdir, gbam, used):
    d = f'{out}/{code}'
    used = float(used)
    meta = pd.read_csv(f'{d}/library.tsv', sep='\t').set_index('ref')
    lib = read_fa(f'{d}/library.fa')
    reads, bases = {}, {}
    names = {}                                         # read name -> library reference (first chunk only, leakage check)
    seg = {}                                           # 45S per-base depth
    L45 = len(lib['rDNA45|unit'])
    cov45 = np.zeros(L45 + 1)
    bams = sorted(glob.glob(f'{d}/map_*.bam'))
    for i, bam in enumerate(bams):
        p = subprocess.Popen([SAMTOOLS, 'view', '-F', '0x904', bam], stdout=subprocess.PIPE, text=True)
        for line in p.stdout:
            f = line.split('\t', 7)
            r, pos, cig = f[2], int(f[3]), f[5]
            al = aligned_len(cig)
            reads[r] = reads.get(r, 0) + 1
            bases[r] = bases.get(r, 0) + al
            if r == 'rDNA45|unit':
                cov45[pos - 1] += 1; cov45[min(L45, pos - 1 + al)] -= 1
            if i == 0 and not r.startswith(('base|', 'mito|')):
                names[f[0]] = r
    t = meta.copy()
    t['reads'] = pd.Series(reads).reindex(t.index).fillna(0).astype(int)
    t['aligned_bases'] = pd.Series(bases).reindex(t.index).fillna(0)
    t['depth'] = t.aligned_bases / t.effective_length
    base = t[t['class'] == 'baseline']
    base_depth = base.aligned_bases.sum() / base.effective_length.sum()
    cv = float(base.depth.std() / base.depth.mean())
    mito_depth = float(t.loc['mito|genome', 'depth'])
    t['x_mito'] = t.depth / mito_depth
    t['copies_per_haploid_genome'] = t.depth / base_depth
    t.reset_index().round(4).to_csv(f'{d}/family_depth.tsv', sep='\t', index=False)
    # 45S segments by barrnap on the unit
    gff = sh([BARRNAP, '--kingdom', 'euk', '--quiet', '-'], input=f'>u\n{lib["rDNA45|unit"]}\n', capture_output=True, text=True).stdout
    genes = [(int(x.split('\t')[3]), int(x.split('\t')[4]), re.search(r'Name=([^;]+)', x).group(1))
             for x in gff.splitlines() if x and not x.startswith('#')]
    cov = np.cumsum(cov45)[:L45]
    g18 = [g for g in genes if g[2].startswith('18S')][0]
    g28 = max([g for g in genes if g[2].startswith('28S')], key=lambda g: g[1] - g[0])
    g58 = [g for g in genes if g[2].startswith('5_8S')]
    segs = [('18S', g18[0], g18[1]), ('ITS1-5.8S-ITS2', g18[1] + 1, g28[0] - 1), ('28S', g28[0], g28[1])]
    if g28[1] < L45 - 1000:
        segs.append(('IGS', g28[1] + 1, L45))
    srows = [{'sample': code, 'segment': n, 'start': a, 'end': b, 'median_depth': float(np.median(cov[a - 1:b])),
              'x_mito': float(np.median(cov[a - 1:b])) / mito_depth, 'copies_per_haploid_genome': float(np.median(cov[a - 1:b])) / base_depth}
             for n, a, b in segs]
    pd.DataFrame(srows).round(3).to_csv(f'{d}/rdna45_segments.tsv', sep='\t', index=False)
    # classes: library reads vs stage 2 peak reads (scaled to the share of read pairs used)
    pk = pd.read_csv(f'{s2}/{code}/peak_annotation.tsv', sep='\t')
    cls_lib = t[~t['class'].isin(['baseline', 'mito'])].groupby('class').reads.sum()
    cls_pk = pk.groupby('class').reads.sum() * used
    comp = pd.DataFrame({'library_reads': cls_lib, 'peak_reads_scaled': cls_pk}).fillna(0)
    comp['ratio_library_to_peaks'] = comp.library_reads / comp.peak_reads_scaled.replace(0, np.nan)
    comp.insert(0, 'sample', code)
    comp.reset_index().rename(columns={'index': 'class'}).round(3).to_csv(f'{d}/class_vs_peaks.tsv', sep='\t', index=False)
    # leakage: genome alignment of the reads assigned to a family in the first chunk
    ci = pd.read_csv(f'{s2}/{code}/class_intervals.tsv', sep='\t')
    pkk = pk[['id', 'start', 'end', 'class']]
    where = {}
    p = subprocess.Popen([SAMTOOLS, 'view', '-F', '0x904', gbam], stdout=subprocess.PIPE, text=True)
    for line in p.stdout:
        f = line.split('\t', 4)
        if f[0] in names:
            where[f[0]] = (f[2], int(f[3]) - 1)
    lk = []
    by_id = {k: g for k, g in pkk.groupby('id')}
    for rn, ref in names.items():
        cls = meta.loc[ref, 'class']
        if rn not in where:
            lk.append((cls, 'not aligned to the genome')); continue
        sid, pos = where[rn]
        g = by_id.get(sid)
        if g is None:
            lk.append((cls, 'elsewhere')); continue
        m = g[(g.start <= pos) & (g.end > pos)]
        if m.empty:
            lk.append((cls, 'elsewhere'))
        else:
            lk.append((cls, 'in a peak of the same class' if (m['class'] == cls).any() else 'in a peak of another class'))
    lk = pd.DataFrame(lk, columns=['class', 'genome_alignment'])
    lt = pd.crosstab(lk['class'], lk.genome_alignment, normalize='index').round(3)
    lt.insert(0, 'reads', lk.groupby('class').size())
    lt.insert(0, 'sample', code)
    lt.reset_index().to_csv(f'{d}/leakage.tsv', sep='\t', index=False)
    s = {'sample': code, 'baseline_fragments': len(base), 'baseline_depth': base_depth, 'baseline_cv': cv,
         'mito_depth': mito_depth, 'mito_copies_per_haploid_genome': mito_depth / base_depth, 'used_fraction': used}
    pd.DataFrame([s]).round(4).to_csv(f'{d}/summary.tsv', sep='\t', index=False)
    print(pd.DataFrame([s]).round(3).T.to_string(header=False))
    print(pd.DataFrame(srows).round(2).to_string(index=False))
    print(comp.round(2).to_string())
    print(lt.to_string())


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'build':
        build(*sys.argv[2:10])
    elif cmd == 'map':
        map_reads(*sys.argv[2:6])
    elif cmd == 'summary':
        summary(*sys.argv[2:8])
