#!/usr/bin/env python3
"""Reads per mitochondrial gene: for every CDS, rRNA, tRNA and control-region (D-loop) feature of
a mitogenome GenBank record, the number of alignments overlapping it (samtools view -c
contig:start-end, so a read overlapping two adjacent genes counts for both).

The GenBank record must be the same sequence (same coordinates) as the mitogenome in the BAM,
e.g. the NCBI RefSeq record whose FASTA was given to prepare_reference.sh -m.

usage: mito_genes.py --bam SAMPLE.mapped.bam --genbank mito.gb [--contig ID] [--samtools PATH] -o OUT.tsv
  --contig  sequence name of the mitogenome in the BAM (default: the GenBank ACCESSION.VERSION)
"""
import argparse
import re
import subprocess
import sys

KEEP = {'CDS', 'rRNA', 'tRNA', 'D-loop', 'misc_feature'}


def parse_genbank(path):
    """Minimal GenBank feature parser: (key, segments [(start, end)], strand, qualifiers)."""
    txt = open(path).read()
    m = re.search(r'^VERSION\s+(\S+)', txt, re.M) or re.search(r'^ACCESSION\s+(\S+)', txt, re.M)
    acc = m.group(1) if m else None
    body = txt.split('\nFEATURES', 1)[1].split('\nORIGIN', 1)[0]
    feats, cur = [], None
    for line in body.splitlines()[1:]:
        if len(line) > 5 and line[5] != ' ':
            key, loc = line[5:21].strip(), line[21:].strip()
            cur = {'key': key, 'loc': loc, 'q': {}, 'last': None}
            feats.append(cur)
        elif cur is not None and line[21:].startswith('/'):
            k, _, v = line[21:].strip()[1:].partition('=')
            cur['q'][k] = v.strip('"')
            cur['last'] = k
        elif cur is not None and cur['last'] is None:
            cur['loc'] += line.strip()            # location continued on the next line
        elif cur is not None:
            cur['q'][cur['last']] += ' ' + line.strip().strip('"')
    out = []
    for f in feats:
        segs = [(int(a), int(b) if b else int(a)) for a, b in re.findall(r'<?(\d+)(?:\.\.>?(\d+))?', f['loc'])]
        out.append((f['key'], segs, '-' if 'complement' in f['loc'] else '+', f['q']))
    return acc, out


def gene_name(key, q):
    if key == 'CDS':
        return q.get('gene') or q.get('product', 'CDS')
    if key == 'rRNA':
        p = (q.get('product', '') + ' ' + q.get('gene', '')).lower()
        if re.search(r'12s|small|rrns|(^|\s)s-rrna', p):
            return '12S rRNA'
        if re.search(r'16s|large|rrnl|(^|\s)l-rrna', p):
            return '16S rRNA'
        return q.get('product') or q.get('gene', 'rRNA')
    if key == 'tRNA':
        return q.get('product') or q.get('gene', 'tRNA')
    return 'D-loop'


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--bam', required=True)
    ap.add_argument('--genbank', required=True)
    ap.add_argument('--contig')
    ap.add_argument('--samtools', default='samtools')
    ap.add_argument('-o', '--out', required=True)
    a = ap.parse_args()

    acc, feats = parse_genbank(a.genbank)
    contig = a.contig or acc
    if not contig:
        sys.exit('could not read the accession from the GenBank file; give --contig')
    rows = []
    for key, segs, strand, q in feats:
        if key not in KEEP:
            continue
        if key == 'misc_feature' and not re.search(r'control region|d-loop', ' '.join(q.values()), re.I):
            continue
        n = 0
        for s, e in segs:   # features crossing the origin have two segments
            r = subprocess.run([a.samtools, 'view', '-c', a.bam, f'{contig}:{s}-{e}'],
                               capture_output=True, text=True, check=True)
            n += int(r.stdout.strip())
        length = sum(e - s + 1 for s, e in segs)
        gtype = {'CDS': 'protein-coding', 'rRNA': 'rRNA', 'tRNA': 'tRNA'}.get(key, 'control region')
        rows.append((gene_name(key, q), gtype, min(s for s, _ in segs), max(e for _, e in segs), strand, length, n))
    if not rows:
        sys.exit('no CDS/rRNA/tRNA/D-loop features found in ' + a.genbank)
    rows.sort(key=lambda r: -r[6])
    with open(a.out, 'w') as fh:
        fh.write('rank\tgene\tgene_type\tstart\tend\tstrand\tlength\treads\treads_per_kb\n')
        for i, r in enumerate(rows, 1):
            fh.write('%d\t%s\t%s\t%d\t%d\t%s\t%d\t%d\t%.1f\n' % ((i,) + r + (r[6] / r[5] * 1000,)))
    print(f'{len(rows)} mitochondrial features, {sum(r[6] for r in rows)} read-feature overlaps -> {a.out}')


if __name__ == '__main__':
    main()
