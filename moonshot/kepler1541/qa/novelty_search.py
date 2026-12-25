"""Repeat the search for earlier claims about the six white-dwarf systems (run it again on the day of submission).

usage (from the worktree):
  python .moonshot-local/slot.py --mem 700 -- python -X utf8 moonshot/kepler1541/qa/novelty_search.py CACHE_DIR
         [--since 2026-12-02] [--parts exofop,archive,skydex,arxiv,zenodo,github] [--minutes 9] [--cpu 9] [--full] [--noindex] [--nopdf] [--only RECORD,RECORD]
--only reads all files of the named Zenodo records (after the index exists). --cpu N stops the run after N seconds of processor time; a run with --cpu 9 is light enough to start without the queue.
Zenodo files are read in order of relevance (records on Gaia DR4 + TESS/Kepler + white dwarfs, stellar companions or epoch velocities first).

Only public data are read and nothing is sent except the query itself. Downloaded files are data: they are never executed.
Every part has a positive control (something known that must come back). A part whose control fails is not valid.
The run stops cleanly after --minutes; start it again and it goes on from the cache.
Hits are written to novelty_hits.csv next to this script. Lines already judged in novelty_check.md are marked "known".
"""
import csv, gzip, html, io, json, os, re, struct, sys, tarfile, time, zipfile
from concurrent.futures import ThreadPoolExecutor
import requests

ARG = sys.argv[1:]
CACHE = ARG[0] if ARG and not ARG[0].startswith('--') else 'novelty_cache'
def opt(name, default):
    return ARG[ARG.index(name) + 1] if name in ARG else default
SINCE, PARTS = opt('--since', '2026-12-02'), opt('--parts', 'exofop,archive,skydex,arxiv,zenodo,github').split(',')
END, CPU = time.time() + 60 * float(opt('--minutes', '9')), float(opt('--cpu', '1e9'))
def over(): return time.time() > END or time.process_time() > CPU
HERE = os.path.dirname(os.path.abspath(__file__)); os.makedirs(CACHE, exist_ok=True)
S = requests.Session(); S.headers['User-Agent'] = 'python-requests'

IDS = {
    'Kepler-1541': ['48353902', '2131643641112197888', 'KOI-4024', 'K04024', '10714072', 'Kepler-1541', '18550888+4801464'],
    'TOI-5761': ['428703516', '548058859427458688', 'TOI-5761', '5761.01', 'TYC 4508-84-1', '03094016+7502514'],
    'TOI-5307': ['369477998', '2581395161599229952', 'TOI-5307', '5307.01', '01033273+0954506', 'UCAC4 500-001613'],
    'TOI-6493': ['445522339', '5505926113861515392', 'TOI-6493', '6493.01', '07315553-4908051', 'UCAC4 205-013714'],
    'CTOI 290048573': ['290048573', '6803255276634099456', 'LP 873-25', '21164532-2547104', 'UCAC4 322-218620'],
    'TIC 238067278': ['238067278', '5504808387274770944', '06571107-5154366', 'UCAC4 191-010062'],
}
PAT = {k: re.compile(r'(?<![\d.])(?:' + '|'.join(re.escape(s) for s in v) + r')(?!\d)') for k, v in IDS.items()}
# places already read and judged in novelty_check.md
KNOWN = ['24578562', '25277292', '25579765', '25228568', '25304384', '24857121', '25580018', '25430916', '25594562', '25503098', '25446210', 'gaia-orbit-transits',
         'gaia-dr4-548058859427458688', '548058859427458688)', 'eclipses-by-appointment', '2612.06171']
CONTROL = ['25228568', '25304384', '24857121', '25580018']      # Zenodo records that must be found again
TEXT = ('.csv', '.txt', '.xml', '.cff', '.rst', '.r', '.sql', '.adql', '.vot', '.tbl', '.md', '.tex', '.py', '.json', '.tsv', '.dat', '.ecsv', '.jsonl', '.html', '.ipynb', '.mrt', '.log', '.yaml')
# binary tables (FITS, numpy, sqlite): the 64-bit Gaia number itself, in both byte orders
BIN = {k: [struct.pack(e + 'q', int(x)) for x in v if len(x) > 17 and x.isdigit() for e in '<>'] for k, v in IDS.items()}
BINEXT, BOX = ('.fits', '.fit', '.npy', '.db', '.sqlite', '.sqlite3', '.pkl'), ('.zip', '.gz', '.tgz', '.tar', '.npz', '.xlsx', '.xz', '.bz2')
LIT = [x.encode() for v in IDS.values() for x in v]        # quick test on the raw bytes before any regular expression
SKIPPED = {}
HITS = []
try:                                    # run at idle priority: other people use this machine
    import ctypes; ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x40)
except Exception: pass

def get(url, n=3, **k):
    for i in range(n):
        try:
            r = S.get(url, timeout=90, **k)
            if r.status_code == 200: return r
            if r.status_code in (403, 404): return None
        except requests.RequestException: pass
        time.sleep(5 * (i + 1))
    return None

def scan(where, name, data, depth=0):
    """Look for our identifiers in one downloaded file; archives are opened in memory, nothing is run or written to disk."""
    low = name.lower()
    if depth > 3: return
    try:
        if low.endswith(('.zip', '.npz', '.xlsx')):
            z = zipfile.ZipFile(io.BytesIO(data))
            for i in z.infolist():
                if not i.is_dir() and i.file_size < 80e6 and wanted(i.filename): scan(where, name + '!' + i.filename, z.read(i), depth + 1)
            return
        if low.endswith(('.tar.gz', '.tgz', '.tar', '.tar.xz', '.tar.bz2')):
            with tarfile.open(fileobj=io.BytesIO(data)) as z:
                for i in z:
                    if i.isfile() and i.size < 80e6 and wanted(i.name): scan(where, name + '!' + i.name, z.extractfile(i).read(), depth + 1)
            return
        if low.endswith('.gz'): return scan(where, name[:-3], gzip.decompress(data), depth + 1)
        if low.endswith('.pdf'):
            import fitz
            data = '\n'.join(p.get_text() for p in fitz.open(stream=data, filetype='pdf')).encode()
        elif low.endswith('.parquet'):
            import pyarrow.parquet as pq
            t = pq.read_table(io.BytesIO(data)); data = '\n'.join('\n'.join(map(str, t[c].to_pylist())) for c in t.column_names if re.search('id|name|tic|toi|star', c, re.I)).encode()
    except Exception as e:
        SKIPPED[where + ' ' + name[-80:]] = str(e)[:60]; return
    if low.endswith(BINEXT):
        for star, v in BIN.items():
            if any(x in data for x in v): add(where, name, star, 'binary table contains the Gaia number')
        if not low.endswith('.fits') and not low.endswith('.fit'): return
    if not any(x in data for x in LIT): return
    text = data.decode('utf-8', 'replace')
    for star, p in PAT.items():
        m = p.search(text)
        if m: add(where, name, star, text[max(0, m.start() - 120):m.end() + 240])

def wanted(n): return n.lower().endswith(TEXT + BINEXT + BOX + ('.pdf', '.parquet'))

def add(where, name, star, line):
    HITS.append(dict(star=star, where=where, file=name[-150:], status='known' if any(k in where + name for k in KNOWN) else 'NEW',
                     line=re.sub(r'\s+', ' ', line)[:400]))

def control(part, ok, text): print(f'[{part}] control {"PASS" if ok else "FAIL: this part is not valid"}: {text}', flush=True)

def exofop():
    r = get('https://exofop.ipac.caltech.edu/tess/download_obsnotes.php?output=pipe')
    t = r.text if r else ''
    rows = re.findall(r'(?ms)^(\d+)\|(\d+)\|([^|]*)\|([^|]*)\|([^|]*)\|([^|]*)\|(.*?)(?=^\d+\|\d+\||\Z)', t)
    known = {'33188', '33548', '36133', '40379', '35515', '36124', '40797', '16942'}
    tics = {v[0]: k for k, v in IDS.items()}
    n = 0
    for i, tic, user, group, tag, date, note in rows:
        if tic in tics:
            n += 1; new = i not in known
            text = re.sub(r'\s+', ' ', html.unescape(re.sub('<[^>]+>', ' ', note)))
            if new: print('   note', i, tics[tic], user, date, text[:200])
            HITS.append(dict(star=tics[tic], where='ExoFOP note ' + i, file=user, status='NEW' if new else 'known', line=text[:400]))
    control('exofop', len(rows) > 33000 and any(x[0] == '33548' for x in rows), f'{len(rows)} notes, {n} on our stars')

def archive():
    u = 'https://exoplanetarchive.ipac.caltech.edu/TAP/sync?format=csv&query='
    r = get(u + "select+distinct+pl_name+from+ps+where+pl_name+in+('Kepler-1541+b','Kepler-1540+b')")
    t = r.text if r else ''
    control('archive', 'Kepler-1540 b' in t, 'Kepler-1541 b listed as a planet: ' + str('Kepler-1541 b' in t))

def skydex():
    r = get('https://skydex.org/llms.txt'); t = r.text if r else ''
    for l in t.split('\n'):
        for star, p in PAT.items():
            if p.search(l): add('skydex.org index', l[:120], star, l)
    control('skydex', '548058859427458688' in t, f'{t.count("](https://skydex.org/")} links in the index')

def github():
    repos = {'munimtechnologies/gaia-orbit-transits'}
    for q in ('gaia dr4 tess', 'gaia-dr4 tess', 'gaia dr4 white dwarf', 'self-lensing gaia', 'toi white dwarf', 'gaia dr4 toi',
              'tess white dwarf binary', 'gaia dr4 companion', 'gaia dr4 eclipsing'):
        r = get('https://api.github.com/search/repositories', params=dict(q=f'{q} pushed:>={SINCE}', sort='updated', per_page=50))
        if r: repos |= {x['full_name'] for x in r.json()['items'] if x['size'] < 60000}
        time.sleep(7)
    done = 0
    for rep in sorted(repos):
        if over(): break
        p = os.path.join(CACHE, 'gh_' + rep.replace('/', '__') + '.zip')
        if not os.path.exists(p):
            r = get('https://codeload.github.com/%s/zip/HEAD' % rep, n=1)
            if not r or len(r.content) > 80e6: continue
            open(p, 'wb').write(r.content)
        scan('github ' + rep, rep + '.zip', open(p, 'rb').read()); done += 1
    control('github', any('gaia-orbit-transits' in h['where'] for h in HITS), f'{done} of {len(repos)} small repositories read')

def zenodo():
    ix = os.path.join(CACHE, 'zenodo_index.json')
    R = json.load(open(ix, encoding='utf-8')) if os.path.exists(ix) else {}
    q = '(gaia OR tess OR "white dwarf" OR eclipsing OR exoplanet OR "planet candidate") AND created:[%s TO *]' % SINCE
    page, new = 1, 0
    while not over() and '--noindex' not in ARG:
        r = get('https://zenodo.org/api/records', params=dict(q=q, size=25, page=page, sort='newest'))
        if not r: break
        h = r.json()['hits']['hits']; fresh = [x for x in h if str(x['id']) not in R]
        for x in fresh:
            R[str(x['id'])] = dict(created=x['created'], concept=x.get('conceptrecid'), title=x['metadata']['title'],
                                   text=re.sub('<[^>]+>', ' ', x['metadata'].get('description', ''))[:6000],
                                   who=[c['name'] for c in x['metadata'].get('creators', [])][:4],
                                   files=[(f['key'], f['size'], f['links']['self']) for f in x.get('files', []) or []])
        new += len(fresh); page += 1; time.sleep(1.1)
        if len(h) < 25 or (not fresh and page > 3 and '--full' not in ARG): break
    a = re.compile(r'\bTESS\b|\bTOI|Kepler|planet candidate|eclips|occult|self-lens|transit|white dwarf|SB1|single-lined|spectroscopic orbit|dark companion|compact', re.I)
    b = re.compile(r'gaia|tess|kepler|exofop|white dwarf', re.I)
    strong = re.compile(r'\bTESS\b|\bTOI|white dwarf|self-lens|occult|eclips|transit', re.I)
    best = re.compile(r'white dwarf|self-lens|occultation|SB1|single-lined|false positive|stellar companion|dark companion|epoch (?:radial )?velocit', re.I)
    fresh = [x for x in R.values() if 'level' not in x]
    for x in fresh:                     # decided once per record: 0 = read first ... 9 = other subject
        t = x['title'] + ' ' + x['text']; d4 = 'DR4' in t
        x['names'] = [star for star, p in PAT.items() if p.search(t)]
        x['level'] = 9 if not (a.search(t) and b.search(t)) else 0 if d4 and best.search(t) and re.search('TOI|TESS|Kepler', t) else 1 if d4 and strong.search(t) else 2
    if fresh or new: json.dump(R, open(ix, 'w', encoding='utf-8'))
    only = set(opt('--only', '').split(',')) - {''}
    for i, x in R.items():
        for star in x['names']: add('zenodo ' + i, x['title'][:80], star, x['title'] + ' ' + x['text'])
    if only: jobs = [(i, k, s, u) for i in only if i in R for k, s, u in R[i]['files'] if s < 120e6 and wanted(k)]
    else: jobs = [(i, k, s, u) for i, x in R.items() if x['level'] < 9 for k, s, u in x['files'] if s < 60e6 and wanted(k)]
    if '--nopdf' in ARG: jobs = [j for j in jobs if not j[1].lower().endswith('.pdf')]      # text of PDFs costs most of the processor time
    rank = lambda j: R[j[0]]['level'] + 3 * (j[2] > 5e6)
    jobs.sort(key=lambda j: (j[0] not in CONTROL, rank(j), -int(j[0]))); seen = os.path.join(CACHE, 'zenodo_only.json' if only else 'zenodo_done.json')
    D = json.load(open(seen, encoding='utf-8')) if os.path.exists(seen) else {}
    todo = [j for j in jobs if j[0] + '|' + j[1] not in D]
    print(f'[zenodo] records {len(R)} (new {new}), relevant files {len(jobs)}, still to read by rank', {k: sum(rank(j) == k for j in todo) for k in range(6)}, 'MB by rank', {k: round(sum(j[2] for j in todo if rank(j) == k) / 1e6) for k in range(6)}, flush=True)
    def one(j):
        if over(): return j, None
        r = get(j[3], n=2); return j, (r.content if r else b'')
    with ThreadPoolExecutor(3) as ex:
        for k in range(0, len(todo), 30):
            if over(): break
            for j, data in ex.map(one, todo[k:k + 30]):
                if data is None: continue
                n = len(HITS)
                if data: scan('zenodo ' + j[0], j[1], data)
                D[j[0] + '|' + j[1]] = [h for h in HITS[n:]] if data else 'unread'
            json.dump(D, open(seen, 'w', encoding='utf-8'))
    for key, v in D.items():            # hits of earlier runs count too
        for h in v if isinstance(v, list) else []:
            h['status'] = 'known' if any(k in h['where'] + h['file'] for k in KNOWN) else 'NEW'      # judged with today's list
            if h not in HITS: HITS.append(h)
    left = sum(j[0] + '|' + j[1] not in D for j in jobs); bad = sum(v == 'unread' for v in D.values())
    got = {h['where'] for h in HITS if h['where'].startswith('zenodo')}
    miss = [c for c in CONTROL if 'zenodo ' + c not in got]
    control('zenodo', not miss, f'control records not found again: {miss}; hits in {len(got)} records, files not yet read {left}, unreadable {bad}')

def arxiv():
    q = 'abs:"white dwarf" AND (abs:TESS OR abs:"Gaia DR4" OR abs:Kepler OR abs:transiting) OR abs:"false positive" AND abs:"Gaia DR4" OR abs:"self-lensing"'
    r = get('https://export.arxiv.org/api/query', params=dict(search_query=q, sortBy='submittedDate', sortOrder='descending', max_results=150))
    E = re.findall(r'(?s)<entry>(.*?)</entry>', r.text if r else ''); n = 0
    for e in E:
        g = lambda t: html.unescape(re.sub(r'\s+', ' ', (re.search(r'(?s)<%s[^>]*>(.*?)</%s>' % (t, t), e) or ['', ''])[1])).strip()
        if g('published')[:10] >= SINCE:
            n += 1; print('   ', g('id')[21:], g('published')[:10], g('title')[:110])
            for star, p in PAT.items():
                if p.search(g('summary') + g('title')): add('arXiv ' + g('id')[21:], g('title'), star, g('summary'))
    control('arxiv', any('2612.16695' in e for e in E), f'{len(E)} papers returned, {n} since {SINCE}; read new titles by eye')

for part in PARTS:
    if over(): print('time is up before', part); break
    globals()[part]()
u = {(h['star'], h['where'], h['file']): h for h in HITS}
with open(os.path.join(HERE, 'novelty_hits.csv'), 'w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, ['star', 'status', 'where', 'file', 'line']); w.writeheader()
    w.writerows(sorted(u.values(), key=lambda h: (h['status'] != 'NEW', h['star'], h['where'])))
print(f'files that could not be opened: {len(SKIPPED)}', list(SKIPPED.items())[:6])
new = [h for h in u.values() if h['status'] == 'NEW']
print(f'hits {len(u)}, not yet judged {len(new)}; processor time {time.process_time():.0f} s')
for h in new[:40]: print('  NEW', h['star'], '|', h['where'], '|', h['file'][-90:], '|', h['line'][:160])
