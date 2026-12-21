"""Shortlist unnamed archaeal species for a SeqCode description: check every genome of each GTDB species
cluster against the SeqCode Registry type genomes and for Candidatus binomials in NCBI organism names;
keep MAG-derived representatives (no culture to pre-empt) from submissions >= 2 years old."""
import pandas as pd, re
m = pd.read_csv('../../.moonshot-local/ar53_metadata.tsv.gz', sep='\t', low_memory=False)
c = pd.read_csv('data/archaea_candidates.csv'); g = pd.read_csv('data/seqcode_registry_genomes.csv')
base = lambda a: str(a)[3:].split('.')[0].replace('GCF_', 'GCA_') if str(a)[:3] in ('GB_', 'RS_') else str(a).split('.')[0].replace('GCF_', 'GCA_')
reg = set(g.accession.map(base))
mem = m.groupby('gtdb_genome_representative')
out = []
for r in c.itertuples():
    grp = mem.get_group(r.accession)
    names = grp.ncbi_organism_name.astype(str)
    cand = sorted({n for n in names if re.match(r'^(Candidatus )?[A-Z][a-z]+ [a-z]{3,}', n) and ' sp.' not in n and 'archaeon' not in n and not n.startswith('uncultured')})
    date = pd.to_datetime(m.loc[m.accession == r.accession, 'ncbi_date'].iloc[0], errors='coerce') if 'ncbi_date' in m else pd.NaT
    out.append(dict(accession=r.accession, species=r.s, family=r.f, n_genomes=len(grp), any_registered=grp.accession.map(base).isin(reg).any(),
                    binomials_in_cluster='; '.join(cand)[:120], date=date, category=r.ncbi_genome_category, submitter=r.ncbi_submitter,
                    level=r.ncbi_assembly_level, contigs=r.contig_count, size_mb=round(r.genome_size / 1e6, 2), gc=round(r.gc_percentage, 1), source=str(r.ncbi_isolation_source)[:60]))
o = pd.DataFrame(out)
o['placeholder_genus'] = o.species.str.extract(r's__(\S+)')[0].str.contains(r'\d|[A-Z]{2,}')
clean = o[~o.any_registered & (o.binomials_in_cluster == '')]
pick = clean[(clean.category == 'derived from metagenome') & (clean.date < '2024-12-21')]
print('candidates', len(o), '| no name anywhere in cluster', len(clean), '| MAG-derived and >= 2 y old', len(pick))
o.to_csv('data/archaea_shortlist_all.csv', index=False); pick.to_csv('data/archaea_shortlist.csv', index=False)
pd.set_option('display.width', 250); pd.set_option('display.max_colwidth', 45)
print(pick.sort_values(['placeholder_genus', 'contigs'], ascending=[False, True])[['accession', 'species', 'family', 'n_genomes', 'date', 'submitter', 'level', 'contigs', 'size_mb', 'gc', 'source']].to_string(index=False))
