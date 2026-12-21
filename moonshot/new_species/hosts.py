"""Fetch the BioSample host / isolation fields for the post-r214 Wellcome Sanger candidates (NCBI E-utilities)."""
import pandas as pd, requests, time, re
c = pd.read_csv('data/archaea_unnamed_post_r214.csv')
c = c[c.submitter.str.contains('SANGER', na=False)].copy()
m = pd.read_csv('../../.moonshot-local/ar53_metadata.tsv.gz', sep='\t', low_memory=False, usecols=['accession', 'ncbi_biosample'])
c = c.merge(m, on='accession', how='left')
E = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
out = []
for bs in c.ncbi_biosample:
    j = requests.get(E + 'esearch.fcgi', params=dict(db='biosample', term=bs, retmode='json'), timeout=60).json()
    ids = j['esearchresult']['idlist']; time.sleep(0.35)
    x = requests.get(E + 'efetch.fcgi', params=dict(db='biosample', id=ids[0]), timeout=60).text if ids else ''
    time.sleep(0.35)
    a = dict(re.findall(r'<Attribute attribute_name="([^"]+)"[^>]*>([^<]*)</Attribute>', x))
    out.append(dict(host=a.get('host', a.get('host scientific name', '')), env=a.get('broad-scale environmental context', ''),
                    loc=a.get('geographic location (country and/or sea)', a.get('geo_loc_name', '')), derived=a.get('sample derived from', '')[:40], tol=a.get('ToLID', a.get('tolid', ''))))
c = pd.concat([c.reset_index(drop=True), pd.DataFrame(out)], axis=1)
c.to_csv('data/sanger_candidates_hosts.csv', index=False)
pd.set_option('display.width', 250); pd.set_option('display.max_colwidth', 40)
print(c[['accession', 'species', 'n_genomes', 'contigs', 'size_mb', 'gc', 'host', 'loc', 'tol']].to_string(index=False))
