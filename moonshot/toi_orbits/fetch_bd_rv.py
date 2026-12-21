"""Epoch RVs for the substellar-mass SB1 matches and validation planets, 8 sources per request (large
requests time out with HTTP 500). Writes .moonshot-local/epoch_rv/x_bd_<k>.zip."""
import os, time, pandas as pd, requests
D = '../../.moonshot-local/epoch_rv'
o = pd.read_csv('data/toi_orbits.csv', dtype={'source_id': str}); o = o[o.match]
ids = sorted(set(o[(o.m2_mjup < 100) | o.toi.isin([185.01, 1476.01, 129.01, 5882.01])].source_id))
have = set()
import zipfile
for f in os.listdir(D):
    try: have |= {n.split('_')[-1][:-4] for n in zipfile.ZipFile(f'{D}/{f}').namelist()}
    except Exception: pass
ids = [i for i in ids if i not in have]; print(len(ids), 'to fetch', flush=True)
for k in range(0, len(ids), 8):
    for a in range(3):
        try:
            r = requests.post('https://gea.esac.esa.int/data-server/data', data=dict(RETRIEVAL_TYPE='EPOCH_PARAMETERS_RVS_SINGLE', FORMAT='csv',
                              RELEASE='Gaia DR4', ID=','.join('Gaia DR4 ' + i for i in ids[k:k + 8])), timeout=900)
            if r.content[:2] == b'PK':
                open(f'{D}/x_bd_{k:03d}.zip', 'wb').write(r.content); print('ok', k, flush=True); break
            print(k, r.status_code, flush=True)
        except Exception as ex: print(k, ex, flush=True)
        time.sleep(15)
