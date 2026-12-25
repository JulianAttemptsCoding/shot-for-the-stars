"""Second-pass prior-art check: targeted Zenodo queries on overfitted / spurious short-period DR4 SB1 orbits, and a grep of the text and small files of
the closest records for the specific points of this note. usage: python novelty2.py out_dir"""
import sys, re, io, time, html, zipfile, requests, pandas as pd, fitz
O = sys.argv[1]; Q = ['"Gaia DR4" AND SB1 AND (overfit OR overfitted OR overfitting)', '"Gaia DR4" AND SB1 AND goodness_of_fit', '"Gaia DR4" AND SB1 AND ("reduced chi-square" OR "reduced chi2" OR "covariance")', '"Gaia DR4" AND ("short-period" OR "short period") AND spurious AND "radial velocity"',
     '"Gaia DR4" AND "minimum mass" AND ("brown dwarf" OR "brown-dwarf" OR substellar) AND SB1', '"Gaia DR4" AND "phase curve" AND binaries', '"Gaia DR4" AND "ellipsoidal" AND SB1', '"Gaia DR4" AND purity AND (SB1 OR spectroscopic)', '"Gaia DR4" AND "brown-dwarf desert"', '"rv_chisq_pvalue" AND "Gaia DR4"']
rows = []
for q in Q:
    for k in range(4):
        r = requests.get('https://zenodo.org/api/records', params=dict(q=q, sort='newest', size=25), timeout=60)
        if r.status_code == 200: break
        time.sleep(8 * (k + 1))
    h = r.json()['hits']; print(h['total'], q, flush=True)
    for x in h['hits']: m = x['metadata']; rows.append(dict(id=x['id'], date=x['created'][:10], title=m['title'], who=m['creators'][0]['name'], text=re.sub(r'\s+', ' ', html.unescape(re.sub('<[^>]+>', ' ', m.get('description', ''))))))
    time.sleep(1.5)
Z = pd.DataFrame(rows).drop_duplicates('id').sort_values('date', ascending=False); old = pd.read_csv(f'{O}/zenodo_hits.csv'); Z.to_csv(f'{O}/zenodo_hits2.csv', index=False)
new = Z[~Z.id.isin(old.id)]; k = re.compile('SB1|single-lined|spectroscopic orbit|brown.dwarf', re.I); print('not in the first search:', len(new))
for r in new.itertuples():
    if k.search(r.title + r.text): print('  ', r.id, r.date, r.who[:20], '|', r.title[:130])
IDS = [25245690, 25125989, 25304384, 25501289, 25451082, 25142658, 24885343, 25020642, 25579765, 25364640, 25364629, 25558270, 25583146, 25594562]; pat = re.compile(r'(overfit\w*|goodness[_ -]of[_ -]fit|inflat\w+ .{0,40}significance|significance .{0,60}inflat\w+|reduced chi|spurious)', re.I)
def txt(n, b):
    if n.lower().endswith('.pdf'): return ' '.join(p.get_text() for p in fitz.open(stream=b, filetype='pdf'))
    if n.lower().endswith('.zip'):
        z = zipfile.ZipFile(io.BytesIO(b)); return ' '.join(z.read(i).decode('utf-8', 'ignore') for i in z.infolist() if i.file_size < 3e6 and i.filename.lower().endswith(('.md', '.txt', '.py', '.tex')))
    return b.decode('utf-8', 'ignore')
for i in IDS:
    j = requests.get(f'https://zenodo.org/api/records/{i}', timeout=60).json(); t = re.sub('<[^>]+>', ' ', j['metadata'].get('description', '')); nf = 0
    for f in j.get('files', []):
        if f['size'] < 12e6 and f['key'].lower().endswith(('.pdf', '.md', '.txt', '.zip', '.tex')): t += ' ' + txt(f['key'], requests.get(f['links']['self'], timeout=90).content); nf += 1
    t = re.sub(r'\s+', ' ', t); H = {}
    for m in pat.finditer(t): H.setdefault(m.group(1).lower()[:22], t[max(0, m.start() - 90):m.end() + 130])
    print(f"== {i} {j['metadata']['creators'][0]['name'][:18]}: {j['metadata']['title'][:90]} | files read {nf}, {len(t)} chars"); [print('     -', v) for v in list(H.values())[:4]]
