"""Same-day sweep for papers 1-3: new Zenodo records (all versions) and arXiv papers on their topics; small text files of the relevant new records are searched for our stars.
usage: python -I sameday.py YYYY-MM-DD"""
import sys, re, json, time, html, urllib.request, urllib.parse, concurrent.futures as cf
D = sys.argv[1]; ID = {'238067278': 'TIC 238067278', '5504808387274770944': 'TIC 238067278', '290048573': 'CTOI 290048573', '6803255276634099456': 'CTOI 290048573', '10714072': 'Kepler-1541', '2131643641112197888': 'Kepler-1541', '4024.01': 'Kepler-1541',
 '466336052': 'EB', '2701727810087638016': 'EB', '34308477': 'EB', '3192336529831629056': 'EB', '115944079': 'EB', '5004789157961968640': 'EB', '149847663': 'EB', '5089212645744372992': 'EB'}
def get(u, n=None): return urllib.request.urlopen(urllib.request.Request(u, headers={'User-Agent': 'research-script/1.0'}), timeout=40).read(n or -1)
R = {}
for q in ('"Gaia DR4" AND (spectroscopic OR SB1 OR orbit OR orbits)', '"Gaia DR4" AND (TESS OR eclipsing OR "white dwarf" OR occultation)', '"white dwarf" AND (TESS OR Kepler)', '"eclipsing binaries" AND TESS'):
    for p in (1, 2, 3):
        try: h = json.loads(get('https://zenodo.org/api/records?' + urllib.parse.urlencode(dict(q=f'({q}) AND created:[{D} TO *]', size=25, page=p, sort='mostrecent', all_versions='true'))))['hits']['hits']
        except Exception as e: print('zenodo', e); break
        for r in h: R[r['id']] = r
        if len(h) < 25: break
        time.sleep(1)
print('Zenodo records since', D, len(R)); K = re.compile(r'spurious|not real|false|single-lined|SB1|white dwarf|occult|eclips|brown.dwarf|conjunction', re.I); F = []
for i, r in sorted(R.items()):
    t = r['metadata']['title']
    if K.search(t): print(i, r['created'][:16], r['metadata']['creators'][0]['name'][:24], '|', t[:135])
    F += [(i, f['key'], f['links']['self'], f['size']) for f in r.get('files', []) if f['size'] < 4e6 and re.search(r'\.(csv|md|txt|tsv|json|tex)$', f['key'], re.I)]
def look(a):
    for w in (0, 20, 40, 60, 60):                        # the server throttles: wait and try again
        time.sleep(w + .5)
        try: t = get(a[2]).decode('utf-8', 'ignore'); break
        except Exception as e: t = None
    if t is None: return a, None
    return a, sorted({ID[k] + ' ' + k for k in ID if re.search(r'(?<![\d.])' + re.escape(k) + r'(?!\d)', t)})
with cf.ThreadPoolExecutor(2) as ex: out = list(ex.map(look, F))
print('files', len(F), 'searched', sum(o is not None for _, o in out)); [print('HIT', a[0], a[1], o) for a, o in out if o]
for q in ('all:"Gaia DR4" AND all:"single-lined"', 'all:"Gaia DR4" AND all:"white dwarf"', 'all:"Gaia DR4" AND all:"eclipsing"', 'all:"Gaia DR4" AND all:spurious'):
    try: t = get('https://export.arxiv.org/api/query?' + urllib.parse.urlencode(dict(search_query=q, sortBy='submittedDate', sortOrder='descending', max_results=12))).decode()
    except Exception as e: print('arxiv', e); continue
    print('arXiv', q); [print('  ', re.search(r'<published>(.{10})', e)[1], re.search(r'abs/([\d.]+)', e)[1], re.sub(r'\s+', ' ', re.search(r'<title>(.*?)</title>', e, re.S)[1])[:120]) for e in t.split('<entry>')[1:] if re.search(r'<published>(.{10})', e)[1] >= D]; time.sleep(3)
