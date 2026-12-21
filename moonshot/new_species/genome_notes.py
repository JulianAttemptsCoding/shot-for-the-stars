"""For each Sanger symbiont candidate, look for the host's Wellcome Open Research genome note in PMC and whether the
note names the archaeal symbiont (Candidatus / sp. nov.)."""
import pandas as pd, requests, time, re, html
c = pd.read_csv('data/sanger_candidates_hosts.csv'); E = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
notes = {}
for h in c.host.dropna().unique():
    g = ' '.join(h.split()[:2]).replace(' sp.', '')
    j = requests.get(E + 'esearch.fcgi', params=dict(db='pmc', term=f'"{g}"[Title] AND "Wellcome Open Res"[Journal]', retmode='json'), timeout=60).json()
    ids = j['esearchresult']['idlist']; time.sleep(0.4); named = ''
    if ids:
        x = requests.get(f'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC{ids[0]}/fullTextXML', timeout=120).text
        t = re.sub(r'\s+', ' ', html.unescape(re.sub(r'<[^>]+>', ' ', x)))
        named = '; '.join(sorted(set(re.findall(r'(?:Candidatus|Ca\.) [A-Z][a-z]+ [a-z]{4,}|[A-Z][a-z]+ [a-z]+ sp\. nov', t))))[:150]
        named = (named or 'none') + f' | archaea mentioned: {len(re.findall("Nitroso|Cenarchae|Methano", t))}'
    notes[h] = (','.join('PMC' + i for i in ids[:2]), named)
c['genome_note'] = c.host.map(lambda h: notes.get(h, ('', ''))[0]); c['note_names'] = c.host.map(lambda h: notes.get(h, ('', ''))[1])
c.to_csv('data/sanger_candidates_hosts.csv', index=False)
pd.set_option('display.width', 250); pd.set_option('display.max_colwidth', 90)
print(c[['species', 'host', 'genome_note', 'note_names']].to_string(index=False))
