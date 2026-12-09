"""Tables S4, S5 and S7 of the Molecular Ecology version (Excel).

S4: robustness checks (taxonomic composition, MAPQ tiers, mismatch profile, competitive mapping, bin size, homopolymers).
S5: public metagenomes (small references, per-sample counts, group summary).
S7: assembly-independent 45S rDNA quantification per segment.
usage: make_tables_s4_s5_s7.py [OUTDIR]   (default: figures/out)
"""
import os, sys
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, '..', 'results')
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, 'out')
LIB = {'CC': 'Common carp', 'CI': 'Grass carp', 'MP': 'Black carp', 'JY': 'Crucian carp',
       'CA60': 'Gibel carp', 'CC60': 'Gibel carp', 'PP': 'Rosy bitterling', 'ZF_Water': 'Zebrafish, tank water',
       'ZF_Skin': 'Zebrafish, skin tissue', 'Salmon_RAS': 'Atlantic salmon, public RAS water (PRJNA1233203, 15 runs pooled)'}
# small references of the public data: species, source assembly, unit region, strand, mitogenome
MINI = [('Atlantic salmon', 'Salmo salar', 'GCF_905237065.1', 'within NC_059442.1:2743001-2774000', '+', 'NC_001960.1'),
        ('Gilthead sea bream', 'Sparus aurata', 'GCA_003309015.1', 'PQWN01002021.1:1-5854', '-', 'NC_024236.1'),
        ('Rainbow trout', 'Oncorhynchus mykiss', 'GCF_013265735.2', 'NC_048571.1:7580615-7586765', '+', 'NC_001717.1'),
        ('Whale shark', 'Rhincodon typus', 'GCF_021869965.1', 'NW_025970364.1:3594-8405 (18S, ITS1, 5.8S and ITS2 only)', '-', 'NC_023455.1'),
        ('Channel catfish', 'Ictalurus punctatus', 'GCF_001660625.3', 'NW_026521094.1:307605-315044', '-', 'NC_003489.1'),
        ('Nile tilapia', 'Oreochromis niloticus', 'GCF_001858045.2', 'NW_020329422.1:1-5745', '-', 'NC_013663.1'),
        ('Striped catfish', 'Pangasianodon hypophthalmus', 'GCF_027358585.1', 'NC_069728.1:790469-798325', '-', 'NC_021752.1'),
        ('Sturgeon', 'Acipenser ruthenus (rDNA); A. baerii (mitogenome)', 'GCF_902713425.1', 'NW_026707652.1:123462-131425', '+', 'NC_017603.1'),
        ('European eel', 'Anguilla anguilla', 'GCF_013347855.1', 'NC_049208.1:11950-19804', '+', 'NC_006531.1'),
        ('Largemouth bass', 'Micropterus salmoides', 'GCF_014851395.1', 'NW_024044245.1:7211-13638', '+', 'NC_008106.1'),
        ('Crucian carp', 'Carassius auratus', 'GCF_003368295.1', 'NW_020524557.1:9337-17157', '', 'NC_002079.1')]


def units():
    rows = []; mn = {}
    for fn in ('rdna_unit_quant.txt', 'rdna_mini_zebrafish_salmon.txt'):
        for l in open(os.path.join(RES, fn)):
            f = l.rstrip('\n').split('\t')
            if f[0] not in LIB: continue
            if 'mito/nuclear' in f:
                mn[f[0]] = (float(f[f.index('mito_mean_depth') + 1]), float(f[f.index('nuclear_mean_depth') + 1]), float(f[f.index('mito/nuclear') + 1]))
            elif f[1] not in ('segment', 'unit'):
                unit = 'main unit'
                if f[1].startswith('rDNA45S'):
                    unit = 'second unit type' if f[1] == 'rDNA45S_B' else 'main unit'; f = [f[0]] + f[2:]
                rows.append((LIB[f[0]], unit, f[1].replace('_rRNA', ' rRNA').replace('5 8S', '5.8S').replace('5_8S', '5.8S'), int(f[2]), int(f[3]), float(f[4]),
                             mn[f[0]][0], mn[f[0]][1], mn[f[0]][2], float(f[5]), float(f[6])))
    d = pd.DataFrame(rows, columns=['Library', 'Unit', 'Segment', 'Start on small reference', 'End', 'Median depth', 'Mitogenome mean depth',
                                    'Nuclear mean depth', 'Mitogenome / nuclear', 'rDNA depth / mitogenome depth', 'rDNA copies per haploid genome'])
    # where the annotated 28S segment starts before the 5.8S rRNA gene it spans 5.8S, ITS2 and 28S: name it accordingly
    for (lib, unit), g in d.groupby(['Library', 'Unit']):
        s58, s28 = g[g.Segment == '5.8S rRNA'], g[g.Segment == '28S rRNA']
        if len(s58) and len(s28) and s28['Start on small reference'].iloc[0] < s58['Start on small reference'].iloc[0]:
            d.loc[s28.index, 'Segment'] = '5.8S+ITS2+28S rRNA'
    d['Segment'] = d.Segment.replace({'18S': '18S rRNA', '28S': '28S rRNA', 'ITS2+28S': 'ITS2+28S rRNA'})
    return d


def main():
    os.makedirs(OUT, exist_ok=True)
    # S4
    k = pd.read_csv(os.path.join(RES, 'kraken_summary.tsv'), sep='\t', index_col=0).rename(columns=LIB); k.index.name = 'Kraken2 (core_nt), 250,000 read pairs per library'
    m = pd.read_csv(os.path.join(RES, 'mapq_summary.tsv'), sep='\t'); m['sample'] = m['sample'].map(lambda x: LIB.get(x, x))
    z = pd.read_csv(os.path.join(RES, 'zero_inflation_sensitivity.tsv'), sep='\t'); z['sample'] = z['sample'].map(lambda x: LIB.get(x, x))
    c = pd.read_csv(os.path.join(RES, 'competitive_assignment.tsv'), sep='\t'); c['source'] = c['source'].map(lambda x: LIB.get(x, x))
    c = c.rename(columns={'to_JY_%': 'to_crucian_carp_%', 'to_CC_%': 'to_common_carp_%', 'to_CI_%': 'to_grass_carp_%', 'to_MP_%': 'to_black_carp_%'})
    idn = []
    for l in open(os.path.join(RES, 'hot_bin_identity.txt')):
        f = l.split('\t')
        if len(f) > 3: idn.append([LIB.get(f[0], f[0]), ('mitogenome' if f[1] == 'mito' else f[1]).replace('hot_nuclear', 'bins denser than the mitogenome').replace('background_nuclear', 'other nuclear bins'), int(f[2][2:])] + [float(x.split(':')[1]) for x in f[3:]])
    idn = pd.DataFrame(idn, columns=['Library', 'Read set', 'Reads examined', 'No mismatch', '> 0 to 2% mismatches', '2-5%', '> 5%'])
    pg = [l.split() for l in open(os.path.join(RES, 'polyG_check.txt'))]
    pg = pd.DataFrame([(LIB.get(f[0], f[0]), int(f[2]), int(f[4]), int(f[6])) for f in pg], columns=['Library', 'Bins denser than the mitogenome', 'With G/C homopolymer >= 20 bp', '>= 12 bp'])
    with pd.ExcelWriter(os.path.join(OUT, 'tableS4_robustness.xlsx')) as w:
        k.to_excel(w, sheet_name='a_composition'); m.to_excel(w, sheet_name='b_MAPQ_tiers', index=False); idn.to_excel(w, sheet_name='c_mismatches', index=False)
        c.to_excel(w, sheet_name='d_competitive_mapping', index=False); z.to_excel(w, sheet_name='e_bin_size', index=False); pg.to_excel(w, sheet_name='f_homopolymers', index=False)
    # S5
    p = pd.read_csv(os.path.join(RES, 'public_per_sample_all.tsv'), sep='\t').drop(columns=['sp'])
    g = pd.read_csv(os.path.join(RES, 'public_group_summary.tsv'), sep='\t')
    with pd.ExcelWriter(os.path.join(OUT, 'tableS5_public_metagenomes.xlsx')) as w:
        pd.DataFrame(MINI, columns=['Species', 'Source species', 'Assembly', '45S rDNA unit', 'Strand', 'Mitogenome']).to_excel(w, sheet_name='a_references', index=False)
        p.to_excel(w, sheet_name='b_samples', index=False); g.to_excel(w, sheet_name='c_groups', index=False)
        s = pd.read_csv(os.path.join(RES, 'public_salmon_per_run.tsv'), sep='\t', comment='#'); s.to_excel(w, sheet_name='d_salmon_RAS_runs', index=False)
    # S7
    units().to_excel(os.path.join(OUT, 'tableS7_rdna_unit.xlsx'), index=False)
    print(os.listdir(OUT))


if __name__ == '__main__':
    main()
