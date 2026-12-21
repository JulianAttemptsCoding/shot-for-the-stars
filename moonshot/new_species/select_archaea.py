"""Unnamed archaeal species in GTDB (latest release) whose representative genome would make strong
SeqCode type material: GTDB placeholder species epithet (sp + digits), MIMAG high quality, CheckM2
completeness >= 98 and contamination <= 1, 5S/16S/23S present, >= 18 tRNA amino acids, <= 5 contigs."""
import pandas as pd, re
m = pd.read_csv('../../.moonshot-local/ar53_metadata.tsv.gz', sep='\t', low_memory=False)
r = m[m.gtdb_representative.astype(str) == 't'].copy()
tax = r.gtdb_taxonomy.str.split(';', expand=True); tax.columns = list('dpcofgs'); r = r.join(tax)
r['placeholder_sp'] = r.s.str.contains(r' sp\d+$')
r['placeholder_g'] = r.g.str.contains(r'\d') | r.g.str.contains(r'[A-Z]{2,}')
num = lambda c: pd.to_numeric(r[c], errors='coerce')
q = (num('checkm2_completeness') >= 98) & (num('checkm2_contamination') <= 1) & (num('ssu_count') >= 1) & (num('lsu_23s_count') >= 1) \
    & (num('lsu_5s_count') >= 1) & (num('trna_aa_count') >= 18) & (num('contig_count') <= 5)
c = r[r.placeholder_sp & q].copy()
print('species reps', len(r), '| placeholder species', r.placeholder_sp.sum(), '| + top quality', len(c))
print(c.groupby('placeholder_g').size().rename({True: 'placeholder genus', False: 'named genus'}).to_dict())
cols = ['accession', 's', 'f', 'checkm2_completeness', 'checkm2_contamination', 'contig_count', 'genome_size', 'gc_percentage', 'ncbi_genome_category', 'ncbi_assembly_level', 'ncbi_isolation_source', 'ncbi_organism_name', 'ncbi_submitter' if 'ncbi_submitter' in c else 'ncbi_bioproject']
c[cols].sort_values(['contig_count', 'checkm2_contamination']).to_csv('data/archaea_candidates.csv', index=False)
pd.set_option('display.width', 250); pd.set_option('display.max_colwidth', 38)
print(c[cols].sort_values(['contig_count', 'checkm2_contamination']).head(40).to_string(index=False))
