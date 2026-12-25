"""Second and third level of the site: category pages, then the figure pages they link to. Resumable (skips files on disk).
usage: python -I crawl2.py OUTDIR SECONDS"""
import sys, os, re, time, concurrent.futures as cf, urllib.request, urllib.parse
out = sys.argv[1]; tmax = time.time()+float(sys.argv[2])
UA = {"User-Agent": "python-requests"}
def fn_of(url): return os.path.join(out, re.sub(r'[^A-Za-z0-9._-]', '_', url.split('://',1)[1]))
def get(url):
    fn = fn_of(url)
    if os.path.exists(fn): return url, open(fn,'rb').read()
    if time.time() > tmax: return url, None
    for k in range(2):
        try:
            r = urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=20)
            b = r.read(); lm = r.headers.get('Last-Modified')
            open(fn,'wb').write(b)
            if lm: open(fn+'.lm','w').write(lm)
            return url, b
        except Exception as e: time.sleep(1+k)
    return url, None
def links(u,b):
    t = b.decode('utf-8','replace'); r = []
    for h in re.findall(r'href\s*=\s*["\']?([^"\' >]+)', t, re.I):
        v = urllib.parse.urljoin(u,h).split('#')[0]
        if v.startswith('https://sicherman.net/') and re.search(r'(\.html?|/)$', v): r.append(v)
    return r
root = "https://sicherman.net/polycur.html"
lev = [root]; seen = {}
for depth in range(4):
    nxt = []
    with cf.ThreadPoolExecutor(4) as ex:
        for u,b in ex.map(get, lev):
            seen[u] = b
            if b: nxt += links(u,b)
    lev = [v for v in dict.fromkeys(nxt) if v not in seen]
    print('depth',depth,'pages',len(seen),'missing',sum(b is None for b in seen.values()),'next',len(lev), flush=True)
open(os.path.join(out,'_urls.txt'),'w').write('\n'.join(f'{fn_of(u)}\t{u}' for u,b in seen.items() if b))
