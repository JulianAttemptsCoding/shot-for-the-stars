"""Sign test, step 1: fetch Gaia DR4 epoch RVs (DataLink, same product as for the six systems) for companions that are KNOWN to transit.
Planets/brown dwarfs with K > 700 m/s come from the NASA archive (published ephemeris, published e, w); transiting brown dwarfs that the archive does not list
(mass limit) are taken from the ExoFOP TOI table with the names given there. usage: python rv_sign_fetch.py <outdir>"""
import sys, io, os, zipfile, time, requests, pandas as pd
from concurrent.futures import ThreadPoolExecutor
od = sys.argv[1]; os.makedirs(od, exist_ok=True); H = {'User-Agent': 'python-requests'}
q = "select pl_name,pl_orbper,pl_orbpererr1,pl_tranmid,pl_tranmiderr1,pl_rvamp,pl_rvamperr1,pl_orbeccen,pl_orblper,pl_bmassj,sy_gaiamag,gaia_dr3_id,tic_id from pscomppars where tran_flag=1 and pl_rvamp>700 and sy_gaiamag<13.2"
f = f'{od}/nasa.csv'
if not os.path.exists(f): open(f, 'wb').write(requests.get('https://exoplanetarchive.ipac.caltech.edu/TAP/sync', params=dict(query=q, format='csv'), headers=H, timeout=120).content)
n = pd.read_csv(f); n['id'] = n.gaia_dr3_id.str.split().str[-1]; ids = dict(zip(n.id, n.pl_name))
t = pd.read_csv('../../gaia_transits/data/toi.txt', sep='|', dtype=str); m = pd.read_csv('../../toi_orbits/data/toi_gaia_rvs.csv', dtype=str).drop_duplicates('tic').set_index('tic').gaia
BD = ['569.01', '503.01', '852.01', '1406.01', '239.01', '2119.01', '1476.01', '811.01', '2521.01', '1417.01', '587.01', '681.01', '746.01', '2533.01', '2490.01', '2336.01', '1608.01', '148.01', '263.01', '4776.01', '4987.01', '5422.01']
b = t[t.TOI.isin(BD)][['TOI', 'TIC ID', 'TFOPWG Disposition', 'Planet Name', 'Period (days)', 'Epoch (BJD)', 'TESS Mag', 'Comments']].copy(); b['id'] = b['TIC ID'].map(m); b.to_csv(f'{od}/toi_bd.csv', index=False)
print(b.to_string()); ids.update({i: 'TOI-' + x for i, x in zip(b.id, b.TOI) if isinstance(i, str) and i not in ids}); L = list(ids); print(len(L), 'sources')
def get(k):
    fn = f'{od}/s{k:03d}.zip'
    if os.path.exists(fn): return k, 'cached'
    for a in range(3):
        try:
            r = requests.post('https://gea.esac.esa.int/data-server/data', data=dict(RETRIEVAL_TYPE='EPOCH_PARAMETERS_RVS_SINGLE', FORMAT='csv', RELEASE='Gaia DR4', ID=','.join('Gaia DR4 ' + i for i in L[k:k + 6])), headers=H, timeout=400)
            if r.content[:2] == b'PK': open(fn, 'wb').write(r.content); return k, 'ok'
            msg = f'{r.status_code} {r.text[:80]!r}'
        except requests.RequestException as ex: msg = str(ex)[:80]
        time.sleep(10)
    return k, msg
with ThreadPoolExecutor(3) as ex:
    for x in ex.map(get, range(0, len(L), 6)): print(x, flush=True)
pd.Series(ids).to_csv(f'{od}/names.csv')
