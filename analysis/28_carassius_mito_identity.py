#!/usr/bin/env python3
"""Compare the consensus mitogenomes of the crucian carp and gibel carp libraries (27_carassius_mito_consensus.sh)
with the complete Carassius mitogenomes of GenBank.

The GenBank records are fetched beforehand, e.g. with the query
  Carassius[Organism] AND mitochondrion[filter] AND 16000:17200[SLEN]
and saved as one FASTA file. Each consensus is trimmed of terminal N, and positions 50-16,500 (the ends of the linear
sequence, where the circular molecule was opened, are left out) are aligned to every record with difflib; differences
at the ends of the record are not counted.

usage: 28_carassius_mito_identity.py GENBANK.fa OUT.tsv LABEL=CONSENSUS.fa [LABEL=CONSENSUS.fa ...]
"""
import difflib
import sys
from concurrent.futures import ProcessPoolExecutor

CORE = (50, 16500)


def fasta(path):
    d, k = {}, None
    for line in open(path):
        if line.startswith('>'):
            k = line[1:].strip(); d[k] = []
        else:
            d[k].append(line.strip().upper())
    return {k: ''.join(v) for k, v in d.items()}


def compare(args):
    core, name, seq = args
    ops = difflib.SequenceMatcher(None, core, seq, autojunk=False).get_opcodes()
    equal = sum(o[2] - o[1] for o in ops if o[0] == 'equal')
    inner = [o for o in ops if o[0] != 'equal' and o[3] > 0 and o[4] < len(seq)]
    sub = sum(min(o[2] - o[1], o[4] - o[3]) for o in inner if o[0] == 'replace')
    indel = sum(abs((o[2] - o[1]) - (o[4] - o[3])) for o in inner)
    return name, sub, indel, equal / len(core) * 100


def main():
    refs = fasta(sys.argv[1])
    rows = []
    for arg in sys.argv[3:]:
        label, path = arg.split('=', 1)
        cons = list(fasta(path).values())[0].strip('N')
        core = cons[CORE[0]:CORE[1]]
        with ProcessPoolExecutor(10) as ex:
            res = list(ex.map(compare, [(core, k, s) for k, s in refs.items()]))
        for name, sub, indel, cov in sorted(res, key=lambda r: (r[1] + r[2], -r[3])):
            acc, _, title = name.partition(' ')
            rows.append((label, acc, title, len(refs[name]), sub, indel, sub + indel, f'{cov:.2f}'))
    with open(sys.argv[2], 'w') as out:
        out.write('library\taccession\ttitle\tlength_bp\tsubstitutions\tindel_bp\tdifferences\tconsensus_matched_%\n')
        for r in rows:
            out.write('\t'.join(map(str, r)) + '\n')
    print('->', sys.argv[2], len(rows), 'rows')


if __name__ == '__main__':
    main()
