"""Run an ADQL query on the Gaia DR4 archive (async) with a small table upload.
usage: gaia_upload.py ids.csv out.csv 'ADQL with tap_upload.t'      (ids.csv needs source_id; only that column is uploaded)"""
import sys, io, time, re, requests, pandas as pd
ids, out, q = sys.argv[1:4]; U = 'https://gea.esac.esa.int/tap-server/tap/async'
d = pd.read_csv(ids, usecols=['source_id']).drop_duplicates()
vot = ('<?xml version="1.0"?><VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE><TABLE><FIELD name="source_id" datatype="long"/><DATA><TABLEDATA>'
       + ''.join(f'<TR><TD>{i}</TD></TR>' for i in d.source_id) + '</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>')
r = requests.post(U, data=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', PHASE='RUN', QUERY=q, UPLOAD='t,param:up'), files={'up': ('t.vot', vot, 'application/x-votable+xml')}, timeout=180, allow_redirects=False)
job = r.headers.get('Location') or re.search(r'<uws:jobId>(.*?)</uws:jobId>', r.text)
if not job: sys.exit('no job: ' + r.text[:500])
job = job if isinstance(job, str) else job.group(1); job = job if job.startswith('http') else f'{U}/{job}'; print('job', job, 'rows up', len(d), flush=True)
t0 = time.time()
while time.time() - t0 < 560:
    try: ph = requests.get(job + '/phase', timeout=60).text.strip()
    except Exception: ph = '?'
    if ph in ('COMPLETED', 'ERROR', 'ABORTED'): break
    time.sleep(6)
print('phase', ph, round(time.time() - t0), 's')
if ph == 'COMPLETED': open(out, 'wb').write(requests.get(job + '/results/result', timeout=600).content); print('rows back', len(pd.read_csv(out)))
else: print(requests.get(job + '/error', timeout=60).text[:900])
