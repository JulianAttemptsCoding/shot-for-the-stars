"""Download the text pages of George Sicherman's polyform site (read only, max 4 at a time).
usage: python -I fetch_pages.py OUTDIR"""
import sys, os, re, time, concurrent.futures as cf, urllib.request, urllib.parse
out = sys.argv[1]; os.makedirs(out, exist_ok=True)
UA = {"User-Agent": "python-requests"}
def get(url):
    fn = os.path.join(out, re.sub(r'[^A-Za-z0-9._-]', '_', url.split('://',1)[1]))
    if os.path.exists(fn): return url, open(fn,'rb').read(), None
    for k in range(3):
        try:
            r = urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=25)
            b = r.read(); lm = r.headers.get('Last-Modified')
            open(fn,'wb').write(b)
            if lm: open(fn+'.lm','w').write(lm)
            return url, b, lm
        except Exception as e:
            err = e; time.sleep(1.5*(k+1))
    return url, None, repr(err)
roots = ["https://sicherman.net/polycur.html", "https://sicherman.net/", "https://userpages.monmouth.com/~colonel/polycur.html",
         "https://erich-friedman.github.io/mathmagic/"]
seen = {}
with cf.ThreadPoolExecutor(4) as ex:
    for u,b,l in ex.map(get, roots):
        seen[u] = b; print(u, None if b is None else len(b), l)
def links(u,b):
    t = b.decode('utf-8','replace')
    r = []
    for h in re.findall(r'href\s*=\s*["\']?([^"\' >]+)', t, re.I):
        v = urllib.parse.urljoin(u,h).split('#')[0]
        if 'sicherman.net' in v and re.search(r'(\.html?|/)$', v): r.append(v)
    return r
base = roots[0] if seen.get(roots[0]) else roots[1]
todo = [v for v in dict.fromkeys(links(base, seen[base] or b'')) if v not in seen]
print('links on index', len(todo))
with cf.ThreadPoolExecutor(4) as ex:
    n = bad = 0
    for u,b,l in ex.map(get, todo):
        seen[u] = b; n += 1; bad += b is None
print('fetched', n, 'failed', bad)
