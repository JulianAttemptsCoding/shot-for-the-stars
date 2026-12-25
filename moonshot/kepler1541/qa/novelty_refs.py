"""Check every reference of the paper against its publisher record: Crossref (journals), arXiv (preprints), Zenodo/DataCite (data sets).
Nothing is typed from memory: authors, year, volume and page below come from these services. Output: novelty_refs.csv"""
import csv, html, re, time, requests
H = {'User-Agent': 'python-requests'}
OLD, NEW = 'in the note', 'to add'
CROSS = {'Agol 2003': ('10.1086/376833', OLD), 'Bedard 2020': ('10.3847/1538-4357/abafbe', OLD), 'Fairnington 2025': ('10.1093/mnras/staf759', OLD),
         'Feliz 2021': ('10.3847/1538-3881/abedb3', OLD), 'Gajdos 2019': ('10.1088/1674-4527/19/3/41', OLD), 'Morton 2016': ('10.3847/0004-637X/822/2/86', OLD),
         'Motherway 2026': ('10.3847/1538-3881/ae3b42', OLD), 'Nauenberg 1972': ('10.1086/151568', OLD), 'Prsa 2022': ('10.3847/1538-4365/ac324a', OLD),
         'Mowlavi 2023': ('10.1051/0004-6361/202245330', NEW), 'Santerne 2013': ('10.1051/0004-6361/201321475', NEW), 'Muirhead 2013': ('10.1088/0004-637X/767/2/111', NEW),
         'Kruse 2014': ('10.1126/science.1251999', NEW), 'Su 2022': ('10.3847/1538-4365/ac7151', NEW)}
ARX = {'2612.06171': OLD, '2612.15775': NEW, '2612.03385': NEW, '2612.15890': NEW, '2612.16695': NEW, '2612.19298': NEW, '2612.39110': NEW,
       '2607.23781': NEW, '2310.12380': NEW, '2601.14378': OLD, '2505.04106': OLD, '2103.05647': OLD}
ZEN = ['24857121', '24969301', '25228568', '25277292', '25304384', '25430916', '25530311', '25580018', '25594562', '25403884']
DATA = {'Gaia DR3 variability (VizieR I/358)': '10.26093/cds/vizier.1358', 'ExoFOP': '10.26134/ExoFOP5'}
out = []
def add(**k): out.append(k); print(k['key'], '|', k['authors'], '|', k['year'], '|', k['where'], '|', k['title'][:80], '|', k['doi'], flush=True)
def get(u, **p):
    for i in range(4):
        try:
            r = requests.get(u, params=p, headers=H, timeout=60)
            if r.ok: return r
            if r.status_code == 404: return None
        except requests.RequestException: pass
        time.sleep(8 * (i + 1))
def names(a): return '; '.join(a[:3]) + (f' (+{len(a) - 3})' if len(a) > 3 else '')
for k, (d, st) in CROSS.items():
    r = get('https://api.crossref.org/works/' + d); time.sleep(.4)
    if not r: print(k, 'NOT FOUND', d); continue
    m = r.json()['message']; c = lambda x: re.sub(r'\s+', ' ', html.unescape(re.sub('<[^>]+>', '', x))).strip()
    add(key=k, status=st, authors=names([a.get('family') or a.get('name', '?') for a in m.get('author', [])]), year=m['issued']['date-parts'][0][0],
        where=f"{c(m['container-title'][0])} {m.get('volume')}, {m.get('page') or m.get('article-number')}", title=c(m['title'][0]), doi=m['DOI'], source='Crossref')
r = get('https://export.arxiv.org/api/query', id_list=','.join(ARX), max_results=40)
for e in re.findall(r'(?s)<entry>(.*?)</entry>', r.text if r else ''):
    g = lambda t: re.sub(r'\s+', ' ', html.unescape((re.search(r'(?s)<%s[^>]*>(.*?)</%s>' % (t, t), e) or [0, ''])[1])).strip()
    i = g('id')[21:]; n = re.findall(r'<name>(.*?)</name>', e)
    add(key='arXiv:' + i, status=ARX.get(i.split('v')[0], NEW), authors=names([x.strip() for x in n if x.strip() != ':']), year=g('published')[:10], where=g('arxiv:journal_ref') or g('arxiv:comment')[:80],
        title=g('title'), doi=g('arxiv:doi'), source='arXiv')
for z in ZEN:
    r = get('https://zenodo.org/api/records/' + z); time.sleep(1.5)
    if not r: print(z, 'NOT READ'); continue
    x = r.json(); add(key='Zenodo ' + z, status=NEW, authors=names([c['name'] for c in x['metadata']['creators']]), year=x['created'][:16] + ' UT', where='version ' + str(x['metadata'].get('version')),
                      title=x['metadata']['title'], doi=x['doi'], source='Zenodo')
for k, d in DATA.items():
    r = get('https://api.datacite.org/dois/' + d)
    if not r: print(k, 'NOT FOUND', d); continue
    a = r.json()['data']['attributes']; add(key=k, status=OLD, authors=names([c['name'] for c in a['creators']]), year=a.get('publicationYear'), where=str(a.get('publisher'))[:60], title=a['titles'][0]['title'], doi=d, source='DataCite')
with open(__file__.replace('.py', '.csv'), 'w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, ['key', 'status', 'authors', 'year', 'where', 'title', 'doi', 'source']); w.writeheader(); w.writerows(out)
print(len(out), 'of', len(CROSS) + len(ARX) + len(ZEN) + len(DATA), 'references confirmed')
