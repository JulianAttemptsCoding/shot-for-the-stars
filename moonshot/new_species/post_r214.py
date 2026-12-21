"""Keep only high-quality unnamed archaeal species (GTDB R232) with no genome in GTDB r214, i.e. outside both Pallen et al.
Candidatus naming batches (r202/r207: IJSEM 2022 doi:10.1099/ijsem.0.005482; r214: zenodo 10810026)."""
import pandas as pd
base = lambda a: str(a)[3:].split('.')[0].replace('GCF_', 'GCA_')
p214 = pd.read_csv('../../.moonshot-local/ar53_taxonomy_r214_renamed.tsv', sep='\t', header=None, names=['acc', 'tax'])
print('r214 file:', len(p214), 'genomes,', p214.tax.str.split(';').str[-1].nunique(), 'species')
in214 = set(p214.acc.map(base))
m = pd.read_csv('../../.moonshot-local/ar53_metadata.tsv.gz', sep='\t', low_memory=False, usecols=['accession', 'gtdb_genome_representative'])
m['in214'] = m.accession.map(base).isin(in214)
cl = m.groupby('gtdb_genome_representative').in214.any()
for fn in ['data/archaea_shortlist_all.csv']:
    s = pd.read_csv(fn); s['cluster_in_r214'] = s.accession.map(cl)
    s.to_csv(fn, index=False)
    new = s[~s.cluster_in_r214 & ~s.any_registered & s.binomials_in_cluster.isna()]
    print('top-quality candidates', len(s), '| cluster absent from r214 and unnamed', len(new))
    pd.set_option('display.width', 250); pd.set_option('display.max_colwidth', 40)
    print(new.sort_values(['placeholder_genus', 'contigs'], ascending=[False, True])[['accession', 'species', 'family', 'n_genomes', 'date', 'category', 'submitter', 'contigs', 'size_mb', 'gc', 'source']].to_string(index=False))
    new.to_csv('data/archaea_unnamed_post_r214.csv', index=False)
