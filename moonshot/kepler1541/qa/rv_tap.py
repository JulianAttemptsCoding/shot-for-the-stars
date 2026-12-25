"""Small client for the public Gaia archive (async TAP). usage: python rv_tap.py out.csv 'ADQL' [maxwait_s]
Written for the QA of the note; independent of the project's own query scripts."""
import sys, time, requests
BASE = 'https://gea.esac.esa.int/tap-server/tap/async'
H = {'User-Agent': 'python-requests'}
def run(adql, maxwait=540, fmt='csv'):
    for k in range(6):
        r = requests.post(BASE, data=dict(REQUEST='doQuery', LANG='ADQL', FORMAT=fmt, PHASE='RUN', QUERY=adql), headers=H, timeout=120, allow_redirects=False)
        if r.status_code in (302, 303) and 'Location' in r.headers: break
        time.sleep(5 * (k + 1))
    else: raise RuntimeError(f'submit failed {r.status_code} {r.text[:300]}')
    job = r.headers['Location']; t0 = time.time(); dt = 2
    while time.time() - t0 < maxwait:
        try: ph = requests.get(job + '/phase', headers=H, timeout=60).text.strip()
        except requests.RequestException: ph = '?'
        if ph in ('COMPLETED', 'ERROR', 'ABORTED'): break
        time.sleep(dt); dt = min(dt * 1.4, 12)
    if ph != 'COMPLETED':
        raise RuntimeError(f'{ph}: ' + (requests.get(job + '/error', headers=H, timeout=60).text[:900] if ph == 'ERROR' else job))
    return requests.get(job + '/results/result', headers=H, timeout=600).content
if __name__ == '__main__':
    out, q = sys.argv[1], sys.argv[2]
    c = run(q, float(sys.argv[3]) if len(sys.argv) > 3 else 540)
    open(out, 'wb').write(c); print('saved', out, len(c), 'bytes,', c.count(b'\n') - 1, 'rows')
