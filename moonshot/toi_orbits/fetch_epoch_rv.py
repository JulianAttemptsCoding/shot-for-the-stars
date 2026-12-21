"""Download Gaia DR4 epoch radial velocities (DataLink EPOCH_PARAMETERS_RVS_SINGLE) for TOI hosts with
>= 6 RVS transits. The server takes ~10 s per source, so: 20 sources per request, 4 requests in parallel,
unconfirmed (PC/APC) hosts first, then the rest (KP/CP/FP serve as controls).
Resumable: batch zips in .moonshot-local/epoch_rv/ are skipped. --concat writes data/epoch_rv.csv.gz."""
import io, os, sys, zipfile, time, pandas as pd, requests
from concurrent.futures import ThreadPoolExecutor
D = '../../.moonshot-local/epoch_rv'; os.makedirs(D, exist_ok=True)
URL = 'https://gea.esac.esa.int/data-server/data'
def concat():
    frames = []
    for f in sorted(os.listdir(D)):
        try:
            z = zipfile.ZipFile(f'{D}/{f}')
            frames += [pd.read_csv(io.BytesIO(z.read(n)), dtype={'source_id': str}) for n in z.namelist()]
        except Exception as ex:  # a zip still being written
            print('skip', f, ex)
    e = pd.concat(frames, ignore_index=True); e.to_csv('data/epoch_rv.csv.gz', index=False)
    print('sources', e.source_id.nunique(), 'epochs', len(e), flush=True)
if '--concat' in sys.argv:
    concat(); sys.exit()
m = pd.read_csv('data/toi_gaia_rvs.csv', dtype={'gaia': str, 'tic': str})
toi = pd.read_csv('../gaia_transits/data/toi.txt', sep='|', dtype=str)
unconf = set(toi.loc[toi['TFOPWG Disposition'].isin(['PC', 'APC']) | toi['TFOPWG Disposition'].isna(), 'TIC ID'])
m = m[m.rv_nb_transits >= 6].copy(); m['pri'] = (~m.tic.isin(unconf)).astype(int)
ids = list(dict.fromkeys(m.sort_values(['pri', 'grvs_mag']).gaia))
batches = [(k, ids[k:k + 20]) for k in range(0, len(ids), 20)]
def get(job):
    k, b = job; fn = f'{D}/p{k:05d}.zip'
    if os.path.exists(fn): return
    for attempt in range(3):
        try:
            r = requests.post(URL, data=dict(RETRIEVAL_TYPE='EPOCH_PARAMETERS_RVS_SINGLE', FORMAT='csv', RELEASE='Gaia DR4',
                              ID=','.join('Gaia DR4 ' + i for i in b)), timeout=900)
            if r.status_code == 200 and r.content[:2] == b'PK':
                open(fn, 'wb').write(r.content); print('batch', k, flush=True); return
            print(k, 'status', r.status_code, flush=True)
        except Exception as ex:
            print(k, 'err', ex, flush=True)
        time.sleep(20)
print('sources', len(ids), 'unconfirmed first:', (m.pri == 0).sum(), 'batches', len(batches), flush=True)
with ThreadPoolExecutor(4) as ex:
    list(ex.map(get, batches))
concat()
