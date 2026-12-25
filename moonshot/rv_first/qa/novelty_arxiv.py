"""arXiv part of the prior-art check (newest first), with retries. usage: python novelty_arxiv.py out_dir"""
import sys, re, time, requests, pandas as pd
O = sys.argv[1]; Q = ['all:"Gaia DR4" AND all:"SB1"', 'all:"Gaia DR4" AND all:"spectroscopic binaries"', 'all:"Gaia DR4" AND all:"brown dwarf"', 'all:"Gaia DR4" AND all:"brown dwarf desert"', 'all:"Gaia DR4" AND all:"ellipsoidal"', 'all:"Gaia DR4" AND all:"spurious"',
     'all:"Gaia" AND all:"SB1" AND all:"spurious"', 'all:"Gaia" AND all:"single-lined" AND all:"brown dwarf" AND all:"TESS"', 'all:"Gaia DR3" AND all:"spectroscopic binary orbits" AND all:"clean"', 'all:"Gaia DR4" AND all:"radial velocity" AND all:"epoch"']
rows = []
for q in Q:
    for k in range(5):
        try:
            r = requests.get('https://export.arxiv.org/api/query', params=dict(search_query=q, sortBy='submittedDate', sortOrder='descending', max_results=40), timeout=60, headers={'User-Agent': 'python-requests'}); E = re.findall(r'<entry>(.*?)</entry>', r.text, re.S); tot = re.search(r'totalResults[^>]*>(\d+)', r.text)
            if r.status_code == 200 and tot and (E or tot.group(1) == '0'): break
        except requests.RequestException as ex: print('err', str(ex)[:60])
        time.sleep(6 * (k + 1))
    else: print('FAILED', q); continue
    g = lambda e, t: re.sub(r'\s+', ' ', re.search(f'<{t}>(.*?)</{t}>', e, re.S).group(1)).strip(); print(tot.group(1), q, flush=True)
    rows += [dict(id=g(e, 'id').split('/')[-1], date=g(e, 'published')[:10], who=g(e, 'name'), title=g(e, 'title'), text=g(e, 'summary')) for e in E]; time.sleep(4)
A = pd.DataFrame(rows).drop_duplicates('id').sort_values('date', ascending=False); A.to_csv(f'{O}/arxiv_hits.csv', index=False); k = re.compile(r'spurious|false.positive|purity|contaminat|brown.dwarf|ellipsoidal|SB1|single-lined', re.I); print(len(A), 'papers; since DR4 (2026-12):', (A.date >= '2026-12').sum())
for r in A[A.date >= '2026-11'].itertuples():
    if k.search(r.title + ' ' + r.text): print('  ', r.id, r.date, r.who[:22], '|', r.title[:120], '|', ', '.join(sorted({m.lower() for m in k.findall(r.text)})))
