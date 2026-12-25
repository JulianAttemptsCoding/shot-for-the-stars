"""Small helper for the public Gaia archive TAP service (async jobs, CSV result)."""
import requests, time, re
U = 'https://gea.esac.esa.int/tap-server/tap'
H = {'User-Agent': 'python-requests'}
def run(q, maxs=540, upload=None, maxrec=2000000):
    d = dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', PHASE='RUN', QUERY=q, MAXREC=str(maxrec))
    files = None
    if upload:                                   # (table name, path of a VOTable file)
        d['UPLOAD'] = f'{upload[0]},param:up'; files = {'up': open(upload[1], 'rb')}
    r = requests.post(U + '/async', data=d, files=files, timeout=300, allow_redirects=False, headers=H)
    job = r.headers.get('Location') or re.search(r'<uws:jobId>(.*?)</uws:jobId>', r.text).group(1)
    job = job if job.startswith('http') else f'{U}/async/{job}'
    t0, w, ph = time.time(), 2, ''
    while time.time() - t0 < maxs:
        ph = requests.get(job + '/phase', timeout=60, headers=H).text.strip()
        if ph in ('COMPLETED', 'ERROR', 'ABORTED'): break
        time.sleep(w); w = min(w * 1.3, 10)
    if ph == 'COMPLETED':
        return requests.get(job + '/results/result', timeout=600, headers=H).content.decode()
    raise RuntimeError(ph + ' ' + job + ' ' + (requests.get(job + '/error', timeout=60).text[:900] if ph == 'ERROR' else ''))
