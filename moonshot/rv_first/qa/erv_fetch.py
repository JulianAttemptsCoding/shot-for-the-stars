"""Gaia DR4 epoch radial velocities (DataLink EPOCH_PARAMETERS_RVS_SINGLE) for the P < 2 d dwarfs: the brown-dwarf-range targets
first, then stellar-mass controls (m2 sin i > 300 M_J) with significance 10-20, then the rest. 4 requests at a time. Resumable.
usage: python erv_fetch.py <cache_dir> [n_max_sources] [sources_per_request] [ids.csv]"""
import os, sys, time, glob, zipfile, requests, numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
D = sys.argv[1]; H = os.path.dirname(os.path.abspath(__file__)); URL = 'https://gea.esac.esa.int/data-server/data'
arg = lambda i, d: type(d)(sys.argv[i]) if len(sys.argv) > i else d
if len(sys.argv) > 4: ids = pd.read_csv(sys.argv[4]).source_id.tolist()
else:
    A = pd.read_csv(f'{H}/../sb1_all_3to10.csv'); S = pd.read_csv(f'{H}/../transit_rate.csv'); A = A[A.period < 2]
    tgt = S[S.dwarf & (S.period < 2)].sort_values('n_sectors', ascending=False).source_id.tolist(); c = A[A.m2sini > 300]
    ids = list(dict.fromkeys(tgt + c[c.significance < 20].source_id.tolist() + A[A.m2sini.between(80, 300, inclusive='right')].source_id.tolist() + c[c.significance >= 20].source_id.tolist()))
have = {int(n.split('_')[-1][:-4]) for f in glob.glob(D + '/*.zip') for n in zipfile.ZipFile(f).namelist()}
ids = [i for i in ids[:arg(2, len(ids))] if i not in have]; q = arg(3, 5); jobs = [ids[k:k + q] for k in range(0, len(ids), q)]; t0 = time.time(); print('on disk', len(have), 'to do', len(ids), flush=True)
def get(b):
    if time.time() - t0 > 480: return
    try:
        r = requests.post(URL, data=dict(RETRIEVAL_TYPE='EPOCH_PARAMETERS_RVS_SINGLE', FORMAT='csv', RELEASE='Gaia DR4', ID=','.join(f'Gaia DR4 {i}' for i in b)), timeout=575 - (time.time() - t0))
        if r.status_code == 200 and r.content[:2] == b'PK': open(f'{D}/s{b[0]}.zip', 'wb').write(r.content); print(len(b), round(time.time() - t0), flush=True); return
        print('status', r.status_code, r.text[:100], flush=True)
    except Exception as ex: print('err', str(ex)[:100], flush=True)
    time.sleep(5)
with ThreadPoolExecutor(4) as ex: list(ex.map(get, jobs))
print('zips on disk', len(os.listdir(D)))
