"""Day-of-submission check: is any star that the note calls unlisted now listed as eclipsing or transiting?

usage:  python novelty_check.py                          all stars marked "unlisted" in novelty_ids.csv
        python novelty_check.py --tic 466336052,34308477 only these
        python novelty_check.py --since 2026-12-24       look at Zenodo and arXiv items from this day on (default: 2026-12-24)
        python novelty_check.py --full                   also ask VizieR for every table that contains the star (about 4 min per star)
        python novelty_check.py --skip zenodo,arxiv      leave out slow parts (first word of the part's name)
        python novelty_check.py --work DIR               where downloads go (default: a folder in the temp directory; safe to reuse)

It prints one line per star:
  PASS        no listing found; every service answered and every control star was found
  INCOMPLETE  no listing found, but a service did not answer or missed its control star: repeat it before submitting
  FAIL        a listing was found (the line says where)
"weak:" notes are entries that are not listings (for example a low-probability class). Read them by eye.
Only star numbers and coordinates are sent. Downloaded files are read as text, never executed. Needs requests; PDFs need pymupdf."""
import argparse, csv, gzip, io, json, os, re, tarfile, tempfile, time, zipfile
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
import requests

HERE = os.path.dirname(os.path.abspath(__file__)); csv.field_size_limit(10**8)
ap = argparse.ArgumentParser(); ap.add_argument('--tic', default=''); ap.add_argument('--since', default='2026-12-24'); ap.add_argument('--full', action='store_true')
ap.add_argument('--skip', default=''); ap.add_argument('--work', default=os.path.join(tempfile.gettempdir(), 'novelty_work')); a = ap.parse_args()
os.makedirs(a.work, exist_ok=True); H = {'User-Agent': 'python-requests'}; SKIP = set(a.skip.split(','))
IDS = {r['tic']: r for r in csv.DictReader(open(HERE + '/novelty_ids.csv', encoding='utf-8'))}
STARS = [t.strip() for t in a.tic.split(',') if t.strip()] or [t for t, r in IDS.items() if r['status'] == 'unlisted']
FOUND = {t: [] for t in STARS}; WEAK = {t: [] for t in STARS}; OPEN = []          # listings, weak notes, services without a valid answer


def get(url, tries=3, timeout=90, **kw):
    err = ''
    for k in range(tries):
        try:
            r = requests.get(url, headers={**H, **kw.pop('headers', {})}, timeout=timeout, **kw)
            if r.status_code == 200: return r
            err = f'HTTP {r.status_code}'; time.sleep(float(r.headers.get('Retry-After') or 5 * (k + 1)) + 1)
        except (requests.RequestException, ValueError) as e: err = type(e).__name__; time.sleep(4 * (k + 1))
    raise RuntimeError(err)


def part(name):                                                                     # run one service; a crash or a missed control is reported, never hidden
    def deco(f):
        if name.split()[0].lower() in SKIP: OPEN.append(name + ' (skipped)'); return f
        t = time.time()
        try: msg = f()
        except Exception as e: msg = 'NO ANSWER: ' + (str(e) or type(e).__name__)[:120]
        if msg and msg.startswith(('NO ANSWER', 'CONTROL')): OPEN.append(f'{name}: {msg}')
        print(f'[{name}] {msg or "ok"} ({time.time() - t:.0f} s)', flush=True); return f
    return deco


# ---------------------------------------------------------------- Gaia DR4
def adql(q):
    U = 'https://gea.esac.esa.int/tap-server/tap/'; d = dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=q)
    for k in range(6):
        try:
            r = requests.post(U + 'sync', data=d, headers=H, timeout=90)
            if r.status_code == 200 and '<' not in r.text[:5]: return list(csv.DictReader(io.StringIO(r.text)))
        except requests.RequestException: pass
        time.sleep(3 + 2 * k)
    job = requests.post(U + 'async', data={**d, 'PHASE': 'RUN'}, headers=H, timeout=90, allow_redirects=False).headers['Location']; job = job if job.startswith('http') else U + 'async/' + job
    for k in range(100):
        ph = requests.get(job + '/phase', headers=H, timeout=60).text.strip()
        if ph in ('COMPLETED', 'ERROR', 'ABORTED'): break
        time.sleep(5)
    if ph != 'COMPLETED': raise RuntimeError('Gaia archive ' + ph)
    return list(csv.DictReader(io.StringIO(get(job + '/results/result', timeout=300).text)))


@part('Gaia DR4 tables')
def _():
    G = {IDS[t]['source_id']: t for t in STARS}; ctl = {'1779546757669063552': 'HD 209458', '4955371367334610048': 'WASP-18'}; S = ','.join(list(G) + list(ctl)); seen = set()
    for x in adql(f'SELECT * FROM gaiadr4.vari_classifier_result WHERE source_id IN ({S})'):
        t = G.get(x['source_id']); c = x.get('classifier_best_class_name') or ''
        if not t:
            if c == 'EP': seen.add(x['source_id'])
            continue
        if c in ('EP', 'ECL') or re.search(r'EA|EB|EW', c): FOUND[t].append(f"Gaia DR4 class {c} ({x.get('classifier_name')} {x.get('classifier_best_class_prob', '')[:5]})")
        for k in ('prob_ep', 'prob_ecl', 'prob_ea_eb'):
            if x.get(k) and float(x[k]) >= .3 and c not in ('EP', 'ECL'): WEAK[t].append(f'Gaia DR4 {k} {float(x[k]):.2f}, no class given')
    for tab in ('vari_eclipsing_binary', 'vari_planetary_transit', 'vari_compact_companion', 'gaia_exoplanet_candidates'):
        for x in adql(f'SELECT * FROM gaiadr4.{tab} WHERE source_id IN ({S})'):
            if x['source_id'] in G: FOUND[G[x['source_id']]].append('Gaia DR4 table ' + tab)
            elif tab == 'vari_planetary_transit': seen.add(tab)
    return None if len(seen) >= 2 else 'CONTROL not found'


# ---------------------------------------------------------------- VSX: live, else the VizieR copy with its date
def sky(t): return float(IDS[t]['ra2000']), float(IDS[t]['dec2000'])


def vizier(src, ra, dec, rad):
    r = get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv', params={'-source': src, '-c': f'{ra:.6f} {dec:+.6f}', '-c.rs': str(rad), '-out.max': '5', '-meta': '1'}, timeout=120).text
    L = [l for l in r.splitlines() if l.strip() and l[0] != '#']; i = next((k for k, l in enumerate(L) if set(l.strip()) <= set('-\t ')), None)
    return ([dict(zip(L[0].split('\t'), (c.strip() for c in l.split('\t')))) for l in L[i + 1:]] if i is not None else []), r


@part('VSX')
def _():
    live = lambda ra, dec: get('https://vsx.aavso.org/index.php', tries=1, timeout=45, params={'view': 'api.list', 'ra': ra, 'dec': dec, 'radius': 0.0056, 'format': 'json'}).json()
    try:
        if 'TZ For' not in json.dumps(live(48.66704, -35.55767)): raise RuntimeError
        for t in STARS:
            j = live(*sky(t)); o = (j.get('VSXObjects') or {}) if isinstance(j, dict) else {}; o = o.get('VSXObject', []) if isinstance(o, dict) else o
            for x in o: FOUND[t].append(f"VSX {x.get('Name')} {x.get('VariabilityType')} P={x.get('Period')}")
        return None
    except Exception: pass
    c, raw = vizier('B/vsx/vsx', 48.66704, -35.55767, 20); v = (re.findall(r'Version (20\d\d-\d\d-\d\d)', raw) or ['?'])[0]
    if not c: return 'CONTROL TZ For not found in the VizieR copy'
    with ThreadPoolExecutor(4) as ex:
        for t, (rows, _) in zip(STARS, ex.map(lambda t: vizier('B/vsx/vsx', *sky(t), 20), STARS)):
            for x in rows: FOUND[t].append(f"VSX {x.get('Name')} {x.get('Type')} P={x.get('Period')}")
    return f'NO ANSWER from the live site; used the VizieR copy, version {v}'


# ---------------------------------------------------------------- catalogues of eclipsing binaries and false positives
CATS = {'J/ApJS/258/16': 'Prsa 2022', 'J/A+A/652/A120': 'IJspeert 2021', 'J/A+A/691/A242': 'IJspeert 2024', 'J/ApJS/279/50': 'Kostov 2025', 'J/MNRAS/488/4905': 'Schanche 2019 (SuperWASP)', 'J/AJ/156/234': 'Collins 2018 (KELT)',
        'J/AJ/156/241': 'Heinze 2018 (ATLAS)', 'II/366': 'ASAS-SN variables', 'J/ApJS/249/18': 'Chen 2020 (ZTF)', 'J/ApJS/237/28': 'Chen 2018 (WISE)', 'B/gcvs/gcvs_cat': 'GCVS'}


@part('eclipsing-binary catalogues')
def _():
    if not vizier('J/MNRAS/488/4905', *sky('198362901'), 20)[0]: return 'CONTROL 1SWASP J170708.55+551303.5 not found'
    J = [(t, c) for t in STARS for c in CATS]
    with ThreadPoolExecutor(4) as ex:
        for (t, c), (rows, _) in zip(J, ex.map(lambda x: vizier(x[1], *sky(x[0]), 20), J)):
            if rows: FOUND[t].append(f'{CATS[c]}: ' + ' '.join(f'{k}={v}' for k, v in rows[0].items() if v and re.search(r'(?i)name|per|type|class|flag|prob', k))[:110])
    if not a.full: return None
    bad = []
    for t in STARS:
        r = ''
        for rad in ('8', '8.1', '7.9'):
            try: r = get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv', tries=1, timeout=560, params={'-c': '%.6f %+.6f' % sky(t), '-c.rs': rad, '-out.max': '3'}).text
            except RuntimeError: continue
            if r.count('#Name: J/MNRAS/') >= 15: break                              # a complete answer reaches the MNRAS tables, a cut-off one does not
        open(f'{a.work}/vizier_{t}.tsv', 'w', encoding='utf-8').write(r)
        if r.count('#Name: J/MNRAS/') < 15: bad.append(t); continue
        for b in re.split(r'(?m)^#RESOURCE=', r)[1:]:
            ti = (re.findall(r'(?m)^#Title: (.*)$', b) or [''])[0]
            if re.search(r'(?i)eclips|EBLM|transit|false pos|planet cand', ti) and re.search(r'(?m)^-[-\t ]+\n[^#\n]', b): WEAK[t].append('VizieR table: ' + ti[:80])
    return f'NO ANSWER complete for the all-table search of {bad}' if bad else None


# ---------------------------------------------------------------- live databases with one page per star
@part('ASAS-SN live')
def _():
    f = lambda ra, dec: re.findall(r'ASASSN-V J\d+\.\d+[+-]\d+\.\d+|/variables/[0-9a-f-]{20,}', get('https://asas-sn.osu.edu/variables', params={'ra': ra, 'dec': dec, 'radius': 0.34}).text)
    if not f(0.0633, 64.6074): return 'CONTROL ASASSN-V J000015.20+643626.5 not found'
    for t in STARS:
        for x in f(*sky(t))[:1]: FOUND[t].append('ASAS-SN ' + x)


@part('TESS eclipsing-binary database (Villanova)')
def _():
    f = lambda t: re.sub(r'\s+', ' ', re.sub('<[^>]+>', ' ', get('https://tessebs.villanova.edu/' + t.zfill(10)).text))
    if 'not in the catalog' in f('91961'): return 'CONTROL TIC 91961 not found'
    for t in STARS:
        s = f(t)
        if 'not in the catalog' in s or 'No associated EB entries' in s: continue
        (FOUND if re.search(r'(?i)in catalog\?\s*(true|yes)', s) else WEAK)[t].append('Villanova page exists' + ('' if re.search(r'(?i)in catalog\?\s*(true|yes)', s) else ' (signal not accepted)'))


@part('ExoFOP')
def _():
    f = lambda t: get(f'https://exofop.ipac.caltech.edu/tess/target.php?id={t}&json').json(); c = f('424865156')
    if not (c.get('tois') or c.get('ctois')): return 'CONTROL TIC 424865156 has no entry'
    for t in STARS:
        j = f(t)
        if j.get('tois') or j.get('ctois'): FOUND[t].append(f"ExoFOP TOI/CTOI {len(j.get('tois') or [])}/{len(j.get('ctois') or [])}")
        for k in ('time_series', 'spectroscopy', 'imaging', 'files'):
            if j.get(k): WEAK[t].append(f'ExoFOP {k} {len(j[k])}')


@part('Planet Hunters TESS Talk')
def _():
    f = lambda q: get('https://talk.zooniverse.org/searches', params={'query': q, 'section': 'project-7929', 'types[]': 'comments'}, headers={'Accept': 'application/vnd.api+json; version=1'}).json()['meta']['searches']['count']
    if not f('142276270'): return 'CONTROL TIC 142276270 not found'
    for t in STARS:
        n = f(t)
        if n: FOUND[t].append(f'Planet Hunters TESS Talk: {n} comments (read them)')


# ---------------------------------------------------------------- text search in files
NUM = {}; OTH = {}
for t, r in IDS.items():
    if t in STARS or t in ('46744354', '389013422', '320687387'):                  # the last three are controls
        for k in ('source_id', 'dr3', 'dr2'):
            if r.get(k): NUM[r[k]] = t
        NUM[t] = t; NUM[t.zfill(10)] = t
        if r.get('tmass'): OTH[r['tmass']] = t
        if r.get('tyc'): x = r['tyc'].split('-'); OTH[f'{int(x[0])}-{int(x[1])}-{x[2]}'] = t; OTH[f'{int(x[0]):04d}-{int(x[1]):05d}-{x[2]}'] = t
NUM['320687387'] = '320687387'; TOK = re.compile(r'(?<![\d.])\d{7,19}(?!\d)'); TO2 = re.compile(r'(?<!\d)(?:\d{1,4}-\d{1,5}-[123]|\d{8}[+-]\d{7})(?!\d)'); TEXT = ('csv', 'tsv', 'txt', 'md', 'json', 'jsonl', 'dat', 'tex', 'ecsv', 'mrt', 'tab', 'html', 'ipynb', 'xml', 'vot', 'log', 'out', 'yaml', 'yml', 'py')


def stars_in(b, name, depth=0):
    n = name.lower(); e = n.rsplit('.', 1)[-1]; got = set()
    if b[:2] == b'PK' and depth < 2:
        z = zipfile.ZipFile(io.BytesIO(b))
        for i in z.infolist():
            if i.file_size < 1.5e8 and i.filename.lower().endswith(TEXT + ('zip', 'gz', 'pdf', 'parquet')): got |= stars_in(z.read(i), i.filename, depth + 1)
        return got
    if b[:2] == b'\x1f\x8b' and depth < 3:
        g = gzip.GzipFile(fileobj=io.BytesIO(b)).read(int(3e8))
        if g[257:262] == b'ustar':
            for m in (t := tarfile.open(fileobj=io.BytesIO(g))):
                if m.isfile() and m.size < 1.5e8 and m.name.lower().endswith(TEXT + ('pdf',)): got |= stars_in(t.extractfile(m).read(), m.name, depth + 1)
            return got
        return stars_in(g, n[:-3], depth + 1)
    if b[:4] == b'%PDF':
        import fitz; s = ' '.join(p.get_text() for p in fitz.open(stream=b, filetype='pdf'))
    elif b[:4] == b'PAR1':
        import pyarrow.parquet as pq; T = pq.read_table(io.BytesIO(b)); s = ' '.join(' '.join(map(str, T[c].to_pylist())) for c in T.column_names if re.search(r'(?i)source|gaia|tic|name|id', c))
    elif e in TEXT or depth: s = b.decode('utf-8', 'ignore')
    else: return got
    return {NUM[x] for x in set(TOK.findall(s)) & NUM.keys()} | {OTH[x] for x in set(TO2.findall(s)) & OTH.keys()}


@part('Zenodo files (all versions)')
def _():
    Q = ['"Gaia DR4" AND (TESS OR eclips* OR transit* OR binary OR binaries OR companion*)', 'TESS AND (eclips* OR transit* OR variable* OR binary OR binaries OR candidates)', '"eclipsing binary" OR "eclipsing binaries" OR "spectroscopic binary" OR "spectroscopic binaries" OR "brown dwarf"', 'Gaia AND (binary OR binaries OR orbit OR orbits OR companion*)']
    D = a.work + '/zenodo_done.txt'; done = set(); R = {}; big = []; lost = 0
    for f in (HERE + '/novelty_zenodo_done.txt', D):
        if os.path.exists(f): done |= set(open(f).read().split())
    for i, want in (('24874720', '46744354'), ('25322567', '389013422')):          # controls: two listings that earlier checks missed
        c = [f for f in get('https://zenodo.org/api/records/' + i).json()['files'] if f['key'].endswith('.csv')]
        if not any(want in stars_in(get(f['links']['self'], timeout=200).content, f['key']) for f in c): return f'CONTROL TIC {want} not found in record {i}'
    for q in Q:
        for p in range(1, 400):
            h = get('https://zenodo.org/api/records', tries=6, params={'q': f'({q}) AND created:[{a.since} TO *]', 'size': 25, 'page': p, 'all_versions': 'true', 'sort': 'mostrecent'}).json()['hits']['hits']
            for x in h: R[x['id']] = x
            time.sleep(2.1)
            if len(h) < 25: break
    J = [(x, f) for x in R.values() for f in x.get('files') or [] if f['checksum'].split(':')[-1] not in done and f['key'].lower().endswith(TEXT + ('zip', 'gz', 'tgz', 'pdf', 'parquet'))]
    with open(D, 'a') as o:
        for x, f in sorted(J, key=lambda j: j[1]['size']):
            if f['size'] > 6e7: big.append(f"{x['id']}/{f['key']}"); continue
            try: s = stars_in(get(f['links']['self'], timeout=300).content, f['key'])
            except Exception: lost += 1; continue
            o.write(f['checksum'].split(':')[-1] + '\n'); o.flush()
            for t in s & set(STARS): FOUND[t].append(f"Zenodo {x['id']} ({x['created'][:10]}, {x['metadata']['creators'][0]['name']}) {f['key'][:50]}")
    print(f'    {len(R)} record versions since {a.since}, {len(J)} new files, {len(big)} larger than 60 MB not read: {big[:5]}, {lost} unreadable')
    return f'NO ANSWER for {lost} files' if lost > .05 * max(1, len(J)) else None


@part('arXiv full texts')
def _():
    N = {'a': 'http://www.w3.org/2005/Atom'}; R = f"submittedDate:[{a.since.replace('-', '')}0000 TO 209912312359]"; L = {}; lost = 0
    if '320687387' not in stars_in(get('https://export.arxiv.org/pdf/2201.01713', timeout=200).content, 'x.pdf', 0): return 'CONTROL TIC 320687387 not found in arXiv:2201.01713'
    for q in ('all:"Gaia DR4" AND all:TESS', 'all:"Gaia DR4" AND all:eclipsing', 'abs:TESS AND abs:eclipsing', 'abs:"Gaia DR4" AND abs:binaries', 'abs:TESS AND abs:"planet candidates"'):
        time.sleep(3.2)
        for x in ET.fromstring(get('https://export.arxiv.org/api/query', tries=5, params={'search_query': f'{q} AND {R}', 'max_results': 200, 'sortBy': 'submittedDate', 'sortOrder': 'descending'}).text).findall('a:entry', N): L[x.find('a:id', N).text.split('/abs/')[1]] = re.sub(r'\s+', ' ', x.find('a:title', N).text)
    for i, ti in L.items():
        time.sleep(3.2)
        try: s = stars_in(get('https://export.arxiv.org/pdf/' + i, timeout=200).content, 'x.pdf')
        except Exception: lost += 1; continue
        for t in s & set(STARS): FOUND[t].append(f'arXiv:{i} {ti[:60]}')
    print(f'    {len(L)} papers since {a.since}, {lost} unreadable'); return f'NO ANSWER for {lost} papers' if lost > .1 * max(1, len(L)) else None


# ---------------------------------------------------------------- verdict
print()
for t in STARS:
    v = 'FAIL' if FOUND[t] else 'INCOMPLETE' if OPEN else 'PASS'
    print(f"{v:10s} TIC {t:>10s}  Gaia DR4 {IDS[t]['source_id']}  {'; '.join(dict.fromkeys(FOUND[t])) or 'no listing found'}" + (f"  | weak: {'; '.join(dict.fromkeys(WEAK[t]))}" if WEAK[t] else ''))
if OPEN: print('\nNot answered or not valid:', *OPEN, sep='\n  - ')
