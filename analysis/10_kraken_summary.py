"""Kraken2 报告汇总（R3-4、R3-7）：每个文库子样本中未分类、细菌、古菌、病毒、真菌、鱼类（辐鳍鱼纲）、目标鱼所在的科、人、其他真核的占比。"""
import glob, os
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); D = os.path.expanduser(os.environ.get('DATA_ROOT', '~/work/edna_revision_2612'))
want = {'unclassified': 'unclassified', 'Bacteria': 'Bacteria', 'Archaea': 'Archaea', 'Viruses': 'Viruses', 'Eukaryota': 'Eukaryota', 'Fungi': 'Fungi',
        'Actinopteri': 'Actinopteri (fish)', 'Cypriniformes': 'Cypriniformes', 'Homo sapiens': 'Homo sapiens', 'Viridiplantae': 'Viridiplantae',
        'Sar': 'SAR (algae/protists)', 'Metazoa': 'Metazoa'}
rows = {}
for f in sorted(glob.glob(D + '/kraken/*.report')):
    s = os.path.basename(f)[:-7]; r = pd.read_csv(f, sep='\t', header=None, usecols=[0, 1, 3, 5], names=['pct', 'n', 'rank', 'name']); r['name'] = r.name.str.strip()
    tot = r.n[r.name.isin(['unclassified', 'root'])].sum(); d = {'pairs': tot}
    for k, lab in want.items():
        v = r.n[r.name == k]; d[lab + ' %'] = round(100 * v.iloc[0] / tot, 3) if len(v) else 0.0
    for sp in ('Carassius gibelio', 'Carassius auratus', 'Carassius carassius'):  # 鲫属内部的种级归属（正文 3.1）
        v = r.n[(r['rank'] == 'S') & (r.name == sp)]; d[sp + ' pairs'] = int(v.iloc[0]) if len(v) else 0
    g = r[(r['rank'] == 'G')].nlargest(6, 'n'); d['top genera'] = '; '.join(f'{a} {100 * b / tot:.2f}%' for a, b in zip(g.name, g.n))
    rows[s] = d
out = pd.DataFrame(rows); pd.set_option('display.width', 250, 'display.max_colwidth', 160); print(out.to_string()); out.to_csv(os.path.join(HERE, '../results/kraken_summary.tsv'), sep='\t')
