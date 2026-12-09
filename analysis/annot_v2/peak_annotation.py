#!/usr/bin/env python3
"""Stage 1 (continued): count reads in the T = 50 peaks, merge them into loci, annotate the loci and compute
the purity of each peak.

Steps (each writes .tmp then renames; a rerun skips finished steps):
  1 reads per peak (samtools bedcov -c on the window BAM); peaks with fewer than MIN_READS reads are dropped
  2 loci: kept peaks closer than LOCUS_GAP merged; reads per locus
  3 recovery: share of the reads in the hotspot bins (>= 50x the mean nuclear bin) that overlap a kept peak
  4 annotation of the locus sequences with dedicated tools:
      barrnap (18S, 5.8S, 28S, 5S rRNA), tRNAscan-SE (tRNA), TRF (tandem repeats), RepeatMasker with the Dfam
      consensus libraries of Cyprinidae and Danio (TEs, satellites, snRNA, rRNA), blastn against the 45S
      rDNA units of the five species (genes and spacers)
  5 purity: for each peak and each functional class, the share of the peak's aligned bases (sum of per-base
    depth, samtools bedcov) that falls on intervals of that class; the peak is assigned the class with the
    largest share, and that share is its purity
  6 comparison with the earlier bin labels (above_mito_function.tsv)

Classes: rDNA45, rDNA5S, satellite (tandem repeat, period >= 100 bp, array >= 500 bp, or RepeatMasker
Satellite), smallRNA (tRNA, snRNA), TE, simple (period < 100 bp or simple/low-complexity), none.
Each base gets one class by priority (rDNA45 > rDNA5S > satellite > smallRNA > TE > simple, the order of the
bin rules); two context rules first: the 20 kb around a 45S rDNA array is rDNA45 (intergenic spacer, kept as
a separate share), a tandem array of 150-400 bp units holding two or more 5S genes is rDNA5S, and any other
tandem array (period >= 100 bp) holding two or more tRNA or snRNA genes is smallRNA (a gene cluster, not a satellite).

usage: peak_annotation.py CODE REF_FASTA PEAK_DIR BIN_COUNTS.tsv.gz ABOVE_MITO_FUNCTION.tsv RDNA45_UNITS.fa [THREADS]
"""
import os
import re
import subprocess
import sys
from io import StringIO

import numpy as np
import pandas as pd

MIN_READS, LOCUS_GAP = 10, 2000
ENV = os.path.expanduser('~/miniconda3/envs')
SAMTOOLS = f'{ENV}/edna_remap/bin/samtools'
BEDTOOLS = f'{ENV}/edna_remap/bin/bedtools'
BARRNAP = f'{ENV}/barrnap09/bin/barrnap'
TRNASCAN = f'{ENV}/genannot/bin/tRNAscan-SE'
TRF = f'{ENV}/repeatmasker/bin/trf'
RM = f'{ENV}/repeatmasker/bin/RepeatMasker'
RMLIB = f'{ENV}/repeatmasker/share/RepeatMasker/Libraries/CONS-Dfam_3.9'
BLASTN, MAKEDB = f'{ENV}/blast_env/bin/blastn', f'{ENV}/blast_env/bin/makeblastdb'
CLASSES = ['rDNA45', 'rDNA5S', 'satellite', 'smallRNA', 'TE', 'simple']
TE_RE = re.compile(r'^(DNA|LINE|SINE|LTR|RC|PLE|Retroposon)')


def sh(cmd, **kw):
    """run a command with the bin directory of its own conda environment first on PATH"""
    exe = cmd[0] if isinstance(cmd, list) else cmd.split()[0]
    env = dict(os.environ)
    if os.path.isabs(exe):
        env['PATH'] = os.path.dirname(exe) + os.pathsep + env['PATH']
    return subprocess.run(cmd, check=True, env=env, **kw)


def done(path):
    return os.path.exists(path)


def save(df, path, **kw):
    df.to_csv(path + '.tmp', sep='\t', index=False, **kw)
    os.replace(path + '.tmp', path)


def bedcov(bed_df, bam, count=False):
    """sum of per-base depth (and read count) over each BED row (columns id, start, end, name)"""
    tmp = bam + '.q.bed'
    bed_df[['id', 'start', 'end', 'name']].to_csv(tmp, sep='\t', header=False, index=False)
    cmd = [SAMTOOLS, 'bedcov'] + (['-c'] if count else []) + [tmp, bam]
    out = sh(cmd, capture_output=True, text=True).stdout
    os.remove(tmp)
    cols = ['id', 'start', 'end', 'name', 'depth_sum'] + (['reads'] if count else [])
    return pd.read_csv(StringIO(out), sep='\t', header=None, names=cols)


def merge_iv(df, gap):
    rows = []
    for sid, g in df.sort_values(['id', 'start']).groupby('id', sort=False):
        for s, e in zip(g.start, g.end):
            if rows and rows[-1][0] == sid and s - rows[-1][2] < gap:
                rows[-1][2] = max(rows[-1][2], e)
            else:
                rows.append([sid, s, e])
    return pd.DataFrame(rows, columns=['id', 'start', 'end'])


def seq_to_genome(name, s, e):
    """locus sequence 'id:start1-end1' (samtools 1-based) + 1-based local [s, e] -> genome 0-based half-open"""
    sid, rng = name.rsplit(':', 1)
    off = int(rng.split('-')[0]) - 1
    lo, hi = min(s, e), max(s, e)
    return sid, off + lo - 1, off + hi


PRIORITY = ['rDNA45', 'rDNA45_IGS', 'rDNA5S', 'smallRNA_array', 'satellite', 'smallRNA', 'TE', 'simple']
FINAL = {'rDNA45': 'rDNA45', 'rDNA45_IGS': 'rDNA45', 'rDNA5S': 'rDNA5S', 'smallRNA_array': 'smallRNA', 'satellite': 'satellite', 'smallRNA': 'smallRNA',
         'TE': 'TE', 'simple': 'simple'}
ARRAY_GAP, IGS_FLANK = 30000, 20000


def subtract(a, b):
    """intervals of a (merged) minus intervals of b (merged); both DataFrames id, start, end"""
    if b.empty or a.empty:
        return a
    out = []
    bb = {k: g[['start', 'end']].to_numpy() for k, g in b.groupby('id')}
    for r in a.itertuples():
        segs = [(r.start, r.end)]
        for s, e in bb.get(r.id, []):
            nxt = []
            for x, y in segs:
                if e <= x or s >= y:
                    nxt.append((x, y)); continue
                if s > x: nxt.append((x, s))
                if e < y: nxt.append((e, y))
            segs = nxt
        out += [(r.id, x, y) for x, y in segs if y > x]
    return pd.DataFrame(out, columns=['id', 'start', 'end'])


def exclusive_classes(ft, d):
    """context rules, then one class per base by PRIORITY.
    rDNA45_IGS: anything within IGS_FLANK of a 45S rDNA array (45S features closer than ARRAY_GAP joined), the
                spacer between units, which carries tandem subrepeats that TRF alone would call satellite
    rDNA5S:     a tandem array (TRF, period 150-400 bp) that contains at least two 5S rRNA genes
    smallRNA_array: any other tandem array (period >= 100 bp) that contains at least two tRNA or snRNA genes"""
    ft = ft.copy()
    extra = []
    g45 = merge_iv(ft[ft['class'] == 'rDNA45'][['id', 'start', 'end']], ARRAY_GAP)
    for r in g45.itertuples():
        extra.append((r.id, max(0, r.start - IGS_FLANK), r.end + IGS_FLANK, 'rDNA45_IGS', 'context:45S array +-20 kb'))
    s5 = ft[ft['class'] == 'rDNA5S']
    sr = ft[(ft['class'] == 'smallRNA')]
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
        f = subtract(merge_iv(f, 1), taken)
        f['class'] = cls
        rows.append(f)
        taken = merge_iv(pd.concat([taken, f[['id', 'start', 'end']]]), 1)
    return pd.concat(rows, ignore_index=True)


def annotate(code, ref, d, units, threads):
    a = f'{d}/annot'
    os.makedirs(a, exist_ok=True)
    fa = f'{a}/loci.fa'
    if not done(fa):
        loci = pd.read_csv(f'{d}/loci.tsv', sep='\t')
        regs = [f'{r.id}:{r.start + 1}-{r.end}' for r in loci.itertuples()]
        with open(fa + '.tmp', 'w') as fh:
            for i in range(0, len(regs), 500):
                fh.write(sh([SAMTOOLS, 'faidx', ref] + regs[i:i + 500], capture_output=True, text=True).stdout)
        os.replace(fa + '.tmp', fa)
    feats = []
    # barrnap
    f = f'{a}/barrnap.gff'
    if not done(f):
        r = sh([BARRNAP, '--kingdom', 'euk', '--threads', threads, '--quiet', fa], capture_output=True, text=True)
        open(f + '.tmp', 'w').write(r.stdout); os.replace(f + '.tmp', f)
    for line in open(f):
        if line.startswith('#') or not line.strip():
            continue
        x = line.rstrip('\n').split('\t')
        name = re.search(r'Name=([^;]+)', x[8]).group(1)
        cls = 'rDNA5S' if name.startswith('5S') else 'rDNA45'
        feats.append((*seq_to_genome(x[0], int(x[3]), int(x[4])), cls, f'barrnap:{name}'))
    # tRNAscan-SE
    f = f'{a}/trnascan.txt'
    if not done(f):
        sh([TRNASCAN, '-E', '-q', '--thread', threads, '-o', f + '.tmp', fa], capture_output=True)
        os.replace(f + '.tmp', f)
    for line in open(f):
        x = line.split()
        if len(x) < 6 or not x[1].isdigit():
            continue
        if x[4] in ('Pseudo', 'Undet'):
            continue
        feats.append((*seq_to_genome(x[0], int(x[2]), int(x[3])), 'smallRNA', f'tRNAscan:tRNA-{x[4]}'))
    # TRF
    f = f'{a}/trf.dat'
    if not done(f):
        sh(f'{TRF} {fa} 2 7 7 80 10 50 2000 -h -ngs > {f}.tmp', shell=True)
        os.replace(f + '.tmp', f)
    seq = None
    for line in open(f):
        if line.startswith('@'):
            seq = line[1:].split()[0]; continue
        x = line.split()
        if len(x) < 5:
            continue
        s, e, period = int(x[0]), int(x[1]), int(x[2])
        cls = 'satellite' if (period >= 100 and e - s + 1 >= 500) else ('simple' if period < 100 else None)
        if cls:
            feats.append((*seq_to_genome(seq, s, e), cls, f'TRF:period{period}x{float(x[3]):.1f}'))
    # RepeatMasker, Dfam consensus libraries of Cyprinidae and Danio
    lib = f'{a}/../../rmlib_cyprinidae_danio.fa'
    if not done(lib):
        with open(lib + '.tmp', 'w') as fh:
            for clade in ('cyprinidae', 'danio'):
                fh.write(open(f'{RMLIB}/{clade}/specieslib').read())
        os.replace(lib + '.tmp', lib)
    f = f'{a}/loci.fa.out'
    if not done(f):
        sh([RM, '-lib', lib, '-pa', str(max(1, int(threads) // 4)), '-no_is', '-dir', a, fa], capture_output=True)
    for line in open(f):
        x = line.split()
        if len(x) < 11 or not x[0].isdigit():
            continue
        rc = x[10]
        if rc.startswith('rRNA'):
            cls = 'rDNA5S' if '5S' in x[9] else 'rDNA45'
        elif rc.startswith(('tRNA', 'snRNA', 'scRNA', 'srpRNA')):
            cls = 'smallRNA'
        elif rc.startswith('Satellite'):
            cls = 'satellite'
        elif TE_RE.match(rc):
            cls = 'TE'
        elif rc.startswith(('Simple_repeat', 'Low_complexity')):
            cls = 'simple'
        else:
            continue
        feats.append((*seq_to_genome(x[4], int(x[5]), int(x[6])), cls, f'RM:{x[9]}#{rc}'))
    # blastn against the 45S rDNA units
    db = f'{d}/../rdna45_units'
    if not done(db + '.nsq') and not done(db + '.ndb'):
        sh([MAKEDB, '-in', units, '-dbtype', 'nucl', '-out', db], capture_output=True)
    f = f'{a}/blast45S.tsv'
    if not done(f):
        sh([BLASTN, '-query', fa, '-db', db, '-evalue', '1e-10', '-num_threads', threads, '-max_target_seqs', '5',
            '-outfmt', '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore', '-out', f + '.tmp'])
        os.replace(f + '.tmp', f)
    if os.path.getsize(f):
        b = pd.read_csv(f, sep='\t', header=None, names=['q', 's', 'pident', 'len', 'qs', 'qe', 'ss', 'se', 'ev', 'bit'])
        for r in b[b.len >= 100].itertuples():
            feats.append((*seq_to_genome(r.q, r.qs, r.qe), 'rDNA45', f'blastn45S:{r.s}:{min(r.ss, r.se)}-{max(r.ss, r.se)}'))
    ft = pd.DataFrame(feats, columns=['id', 'start', 'end', 'class', 'evidence'])
    save(ft, f'{d}/features.tsv')
    return ft


def main():
    code, ref, d, counts, above_file, units = sys.argv[1:7]
    threads = sys.argv[7] if len(sys.argv) > 7 else '8'
    bam = f'{d}/windows.bam'
    st = pd.read_csv(f'{d}/coverage_stats.tsv', sep='\t').iloc[0]

    # 1 reads per peak
    pk = pd.read_csv(f'{d}/peaks_T50.tsv', sep='\t')
    if not done(f'{d}/peaks_counted.tsv'):
        c = bedcov(pk.rename(columns={'peak': 'name'}), bam, count=True)
        pk = pk.merge(c[['name', 'depth_sum', 'reads']].rename(columns={'name': 'peak'}), on='peak')
        pk['kept'] = pk.reads >= MIN_READS
        save(pk, f'{d}/peaks_counted.tsv')
    pk = pd.read_csv(f'{d}/peaks_counted.tsv', sep='\t')
    kept = pk[pk.kept].copy()

    # 2 loci
    if not done(f'{d}/loci.tsv'):
        lo = merge_iv(kept, LOCUS_GAP)
        lo['name'] = [f'{code}_L{i + 1:04d}' for i in range(len(lo))]
        c = bedcov(lo, bam, count=True)
        lo = lo.merge(c[['name', 'depth_sum', 'reads']], on='name')
        lab = pk.drop_duplicates('id').set_index('id').chrom
        lo.insert(1, 'chrom', lo.id.map(lab))
        lo['length'] = lo.end - lo.start
        lo['mean_fold'] = lo.depth_sum / lo.length / st.mean_nuclear_coverage
        lo['mean_vs_mito'] = lo.depth_sum / lo.length / st.mean_mito_coverage
        lo['n_peaks'] = [((kept.id == r.id) & (kept.start >= r.start) & (kept.end <= r.end)).sum() for r in lo.itertuples()]
        save(lo.sort_values('reads', ascending=False), f'{d}/loci.tsv')
    lo = pd.read_csv(f'{d}/loci.tsv', sep='\t')

    # 3 recovery of the reads in the hotspot bins
    if not done(f'{d}/recovery.tsv'):
        b = pd.read_csv(counts, sep='\t', dtype={'chromosome': str})
        nuc = b[b.type == 'chromosome']
        nuc[nuc.reads >= 50 * nuc.reads.mean()][['sequence', 'start', 'end']].to_csv(f'{d}/hot_bins.bed', sep='\t', header=False, index=False)
        kept[['id', 'start', 'end']].to_csv(f'{d}/kept.bed', sep='\t', header=False, index=False)
        hot = pd.read_csv(f'{d}/hot_bins.bed', sep='\t', header=None, names=['id', 'start', 'end'])
        n_hot = int(sh(f'{SAMTOOLS} view -c -M -L {d}/hot_bins.bed {bam}', shell=True, capture_output=True, text=True).stdout)
        n_both = int(sh(f'{SAMTOOLS} view -u -M -L {d}/hot_bins.bed {bam} | {SAMTOOLS} view -c -L {d}/kept.bed -',
                        shell=True, capture_output=True, text=True).stdout)
        save(pd.DataFrame([{'sample': code, 'hotspot_bins': len(hot), 'reads_in_hotspot_bins': n_hot,
                            'of_which_in_kept_peaks': n_both, 'recovery': n_both / max(n_hot, 1),
                            'kept_peaks': len(kept), 'dropped_peaks_lt10_reads': int((~pk.kept).sum()), 'loci': len(lo)}]),
             f'{d}/recovery.tsv')
    print(pd.read_csv(f'{d}/recovery.tsv', sep='\t').T.to_string(header=False), flush=True)

    # 4 annotation
    ft = pd.read_csv(f'{d}/features.tsv', sep='\t') if done(f'{d}/features.tsv') else annotate(code, ref, d, units, threads)

    # 5 purity per peak: exclusive class intervals by priority, then the share of aligned bases on each class
    if not done(f'{d}/peak_purity.tsv'):
        ex = exclusive_classes(ft, d)
        save(ex, f'{d}/class_intervals.tsv')
        kb = kept[['id', 'start', 'end', 'peak']].rename(columns={'peak': 'name'})
        kb.to_csv(f'{d}/_k.bed', sep='\t', header=False, index=False)
        rows = []
        for cls in PRIORITY:
            f = ex[ex['class'] == cls][['id', 'start', 'end']]
            if f.empty:
                continue
            f.to_csv(f'{d}/_f.bed', sep='\t', header=False, index=False)
            x = sh(f'{BEDTOOLS} intersect -a {d}/_k.bed -b {d}/_f.bed', shell=True, capture_output=True, text=True).stdout
            if x.strip():
                iv = pd.read_csv(StringIO(x), sep='\t', header=None, names=['id', 'start', 'end', 'name'])
                rows += [(n, cls, v) for n, v in bedcov(iv, bam).groupby('name').depth_sum.sum().items()]
        for f in ('_k.bed', '_f.bed'):
            os.remove(f'{d}/{f}')
        p = kept.set_index('peak')
        share = pd.DataFrame(rows, columns=['peak', 'class', 'depth']).pivot_table(index='peak', columns='class', values='depth', aggfunc='sum') \
            .reindex(index=p.index, columns=PRIORITY).fillna(0).div(p.depth_sum, axis=0).clip(upper=1)
        grouped = pd.DataFrame({c: share[[k for k in PRIORITY if FINAL[k] == c]].sum(axis=1) for c in CLASSES})
        main_cls = grouped.drop(columns='simple').idxmax(axis=1)
        purity = grouped.drop(columns='simple').max(axis=1)
        out = p[['id', 'chrom', 'start', 'end', 'length', 'reads', 'mean_fold', 'mean_vs_mito']].copy()
        out['class'] = np.where(purity > 0, main_cls, 'none')
        out['purity'] = purity
        out['annotated_share'] = grouped.drop(columns='simple').sum(axis=1).clip(upper=1)
        for c in CLASSES:
            out[f'share_{c}'] = grouped[c]
        out['share_rDNA45_IGS_context'] = share['rDNA45_IGS']
        out['locus'] = ''
        for r in lo.itertuples():
            m = (out.id == r.id) & (out.start >= r.start) & (out.end <= r.end)
            out.loc[m, 'locus'] = r.name
        save(out.reset_index().round(4), f'{d}/peak_purity.tsv')
    out = pd.read_csv(f'{d}/peak_purity.tsv', sep='\t')

    # 6 comparison with the earlier bin labels (bins denser than the mitogenome)
    if not done(f'{d}/bin_vs_peak.tsv'):
        ab = pd.read_csv(above_file, sep='\t')
        ab = ab[ab['sample'] == code]
        rows = []
        for b in ab.itertuples():
            m = out[(out.id == b.id) & (out.end > b.start) & (out.start < b.end)]
            if m.empty:
                rows.append((b.bin, b.func, '', '', np.nan, np.nan, 0)); continue
            ov = np.minimum(m.end, b.end) - np.maximum(m.start, b.start)
            w = (m.reads * ov / m.length)
            cls = w.groupby(m['class']).sum().idxmax()
            rows.append((b.bin, b.func, cls, m.locus.iloc[0], float((m.purity * w).sum() / w.sum()),
                         float(ov.sum() / 1000), len(m)))
        cmp_ = pd.DataFrame(rows, columns=['bin', 'old_class', 'peak_class', 'locus', 'purity_w', 'bin_covered_by_peaks', 'n_peaks'])
        save(cmp_, f'{d}/bin_vs_peak.tsv')
    cmp_ = pd.read_csv(f'{d}/bin_vs_peak.tsv', sep='\t')

    # summary
    w = out.reads
    summ = {'sample': code, 'kept_peaks': len(out), 'loci': len(lo),
            'peaks_above_mito': int((out.mean_vs_mito > 1).sum()),
            'median_peak_length': int(out.length.median()),
            'purity_median_readweighted': float(np.average(out.purity, weights=w)) if len(out) else np.nan,
            'reads_in_peaks_purity_ge_0.5': float(w[out.purity >= 0.5].sum() / w.sum()),
            'reads_in_unannotated_peaks': float(w[out['class'] == 'none'].sum() / w.sum()),
            'above_mito_bins': len(cmp_), 'bins_in_a_peak': int((cmp_.n_peaks > 0).sum()),
            'bin_class_agreement': float((cmp_.old_class == cmp_.peak_class)[cmp_.n_peaks > 0].mean()) if len(cmp_) else np.nan}
    for c in CLASSES + ['none']:
        summ[f'reads_{c}'] = float(w[out['class'] == c].sum() / w.sum())
    am = out[out.mean_vs_mito > 1]
    summ['above_mito_peaks'] = len(am)
    for c in CLASSES + ['none']:
        summ[f'above_mito_reads_{c}'] = float(am.reads[am['class'] == c].sum() / am.reads.sum()) if len(am) else np.nan
    summ['reads_rDNA45_via_IGS_context'] = float((out.share_rDNA45_IGS_context * out.reads).sum() / w.sum())
    save(pd.DataFrame([summ]).round(4), f'{d}/summary.tsv')
    print(pd.DataFrame([summ]).round(3).T.to_string(header=False))


if __name__ == '__main__':
    main()
