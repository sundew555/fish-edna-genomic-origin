#!/usr/bin/env python3
"""Classify the sequences of a reference FASTA and choose the set used for mapping.

Reads the FASTA headers (one per line, as printed by `grep '>'`) and assigns each sequence
an ID (first word), a short label and a type:

  chromosome  header names a chromosome or linkage group ("chromosome A1", "linkage group LG3");
              the label is that name (A1, LG3); "unlocalized" scaffolds are not chromosomes
  mito        header mentions the mitochondrion / mitogenome, or the ID is given with --mito-id;
              label MT
  unplaced    everything else (unplaced scaffolds, contigs); label = ID

Selection (written to --selected, one ID per line, in output order):
  --list FILE        exactly these IDs, in this order (e.g. to reproduce a published analysis)
  default            all chromosomes (FASTA order), then the mitogenome
  --keep-unplaced    chromosomes, unplaced sequences, then the mitogenome

usage: make_seq_info.py headers.txt seq_info.tsv selected.txt [--mito-id ID ...] [--list FILE] [--keep-unplaced]
"""
import argparse
import re
import sys

CHROM = re.compile(r'\b(?:chromosome|linkage group)\s+([A-Za-z0-9_.-]+)', re.I)
MITO = re.compile(r'mitochondri|mitogenome', re.I)


def classify(header, mito_ids):
    sid = header[1:].split()[0] if header.startswith('>') else header.split()[0]
    desc = header.split(None, 1)[1] if len(header.split(None, 1)) > 1 else ''
    if sid in mito_ids or MITO.search(desc):
        return sid, 'MT', 'mito'
    m = CHROM.search(desc)
    if m and not re.search(r'unlocalized|unplaced', desc, re.I):
        return sid, m.group(1).rstrip(','), 'chromosome'
    return sid, sid, 'unplaced'


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('headers')
    ap.add_argument('seq_info')
    ap.add_argument('selected')
    ap.add_argument('--mito-id', action='append', default=[])
    ap.add_argument('--list')
    ap.add_argument('--keep-unplaced', action='store_true')
    a = ap.parse_args()

    rows = [classify(h.strip(), set(a.mito_id)) for h in open(a.headers) if h.strip()]
    ids = [r[0] for r in rows]
    if len(set(ids)) != len(ids):
        sys.exit('duplicate sequence IDs in the reference FASTA')
    n_mt = sum(r[2] == 'mito' for r in rows)
    if n_mt > 1:
        sys.exit(f'{n_mt} sequences look mitochondrial; give the one to use with --list')

    if a.list:
        sel = [l.strip() for l in open(a.list) if l.strip()]
        missing = sorted(set(sel) - set(ids))
        if missing:
            sys.exit('IDs in --list not found in the FASTA: ' + ', '.join(missing[:10]))
    else:
        keep = {'chromosome', 'unplaced'} if a.keep_unplaced else {'chromosome'}
        sel = [r[0] for r in rows if r[2] in keep] + [r[0] for r in rows if r[2] == 'mito']
    if not any(r[2] == 'chromosome' for r in rows if r[0] in sel):
        print('warning: no chromosome-level sequence recognised in the headers; '
              'all sequences are treated as unplaced', file=sys.stderr)
    if not any(r[2] == 'mito' for r in rows if r[0] in sel):
        print('warning: no mitogenome in the selected reference (add one with -m)', file=sys.stderr)

    with open(a.seq_info, 'w') as fh:
        fh.write('id\tlabel\ttype\n')
        info = {r[0]: r for r in rows}
        for sid in sel:
            fh.write('\t'.join(info[sid]) + '\n')
    with open(a.selected, 'w') as fh:
        fh.write('\n'.join(sel) + '\n')
    counts = {t: sum(1 for s in sel if dict((r[0], r[2]) for r in rows)[s] == t) for t in ('chromosome', 'unplaced', 'mito')}
    print('selected: %d chromosomes, %d unplaced, %d mitogenome' % (counts['chromosome'], counts['unplaced'], counts['mito']))


if __name__ == '__main__':
    main()
