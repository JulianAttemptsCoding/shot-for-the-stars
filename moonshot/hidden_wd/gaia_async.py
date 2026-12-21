"""Run an ADQL query on the Gaia archive via the async TAP queue (sync is often overloaded). Usage: gaia_async.py out.csv 'ADQL'"""
import sys, time, requests, re
out, q = sys.argv[1], sys.argv[2]; U = 'https://gea.esac.esa.int/tap-server/tap/async'
r = requests.post(U, data=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', PHASE='RUN', QUERY=q), timeout=120, allow_redirects=False)
job = r.headers.get('Location') or re.search(r'<uws:jobId>(.*?)</uws:jobId>', r.text).group(1)
job = job if job.startswith('http') else f'{U}/{job}'; print('job', job, flush=True)
for i in range(240):
    ph = requests.get(job + '/phase', timeout=60).text.strip()
    if ph in ('COMPLETED', 'ERROR', 'ABORTED'): break
    time.sleep(15)
print('phase', ph)
if ph == 'COMPLETED':
    open(out, 'wb').write(requests.get(job + '/results/result', timeout=600).content); print('saved', out)
else: print(requests.get(job + '/error', timeout=60).text[:800])
