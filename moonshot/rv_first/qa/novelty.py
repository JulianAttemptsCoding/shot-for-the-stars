"""Prior-art search for a test of Gaia DR4 SB1 orbits. Zenodo (newest first, all records since 1 Dec 2026) and arXiv, by topic.
usage: python novelty.py out_dir. Writes zenodo_hits.csv and arxiv_hits.csv with title, date, creators, id and a text snippet."""
import sys, re, time, html, requests, pandas as pd, xml.etree.ElementTree as ET
O = sys.argv[1]
ZQ = ['"Gaia DR4" AND (SB1 OR "single-lined" OR "spectroscopic binaries" OR "spectroscopic orbits")', '"Gaia DR4" AND ellipsoidal', '"Gaia DR4" AND TESS AND orbits',
      '"Gaia DR4" AND spurious AND (orbit OR orbits OR binaries)', '"Gaia DR4" AND "brown dwarf" AND (spectroscopic OR "radial velocity")', '"Gaia DR4" AND (goodness_of_fit OR "goodness of fit" OR overfit OR overfitted)',
      '"nss_two_body_orbit"', '"Gaia DR4" AND vbroad', '"Gaia DR4" AND "false alarm" AND (orbit OR orbits)', '"Gaia" AND "single-lined" AND TESS AND "phase curve"', '"Gaia DR4" AND ("tidal circularization" OR eccentricity) AND SB1',
      '"Gaia DR4" AND "non-single star"', '"Gaia DR4" AND significance AND SB1', '"Gaia DR3" AND SB1 AND spurious']
rows = []
for q in ZQ:
    for page in (1, 2):
        for k in range(4):
            r = requests.get('https://zenodo.org/api/records', params=dict(q=q, sort='newest', size=25, page=page), timeout=60)
            if r.status_code == 200: break
            time.sleep(8 * (k + 1))
        if r.status_code != 200: print('fail', q, r.status_code); break
        h = r.json()['hits']; print(f'{h["total"]:5d}  p{page} {q}', flush=True)
        for x in h['hits']:
            m = x['metadata']; d = re.sub(r'\s+', ' ', html.unescape(re.sub('<[^>]+>', ' ', m.get('description', ''))))
            rows.append(dict(id=x['id'], date=x.get('created', '')[:10], pub=m.get('publication_date'), title=m['title'], who='; '.join(c['name'] for c in m.get('creators', []))[:100], files='; '.join(f['key'] for f in x.get('files', []))[:300], q=q, text=d[:3000]))
        if len(h['hits']) < 25: break
        time.sleep(2)
Z = pd.DataFrame(rows).drop_duplicates('id').sort_values('date', ascending=False); Z.to_csv(f'{O}/zenodo_hits.csv', index=False); print('zenodo unique', len(Z))
AQ = ['all:"Gaia DR4" AND all:"single-lined"', 'all:"Gaia DR4" AND all:"spectroscopic binaries"', 'all:"Gaia DR4" AND all:TESS AND all:orbit', 'all:"Gaia DR4" AND all:"brown dwarf"', 'all:"Gaia DR4" AND all:spurious',
      'all:"Gaia DR3" AND all:"single-lined" AND all:TESS', 'all:"Gaia" AND all:SB1 AND all:spurious', 'all:"Gaia" AND all:ellipsoidal AND all:"spectroscopic binaries"', 'all:"Gaia" AND all:"tidal circularization" AND all:SB1']
rows = []; ns = {'a': 'http://www.w3.org/2005/Atom'}
for q in AQ:
    r = requests.get('https://export.arxiv.org/api/query', params=dict(search_query=q, sortBy='submittedDate', sortOrder='descending', max_results=40), timeout=60)
    e = ET.fromstring(r.content).findall('a:entry', ns); print(f'{len(e):5d}  {q}', flush=True)
    for x in e: rows.append(dict(id=x.find('a:id', ns).text, date=x.find('a:published', ns).text[:10], title=re.sub(r'\s+', ' ', x.find('a:title', ns).text), who='; '.join(a.find('a:name', ns).text for a in x.findall('a:author', ns))[:80], q=q, text=re.sub(r'\s+', ' ', x.find('a:summary', ns).text)))
    time.sleep(3.2)
A = pd.DataFrame(rows).drop_duplicates('id').sort_values('date', ascending=False); A.to_csv(f'{O}/arxiv_hits.csv', index=False); print('arxiv unique', len(A))
