"""Gaia DR4 epoch photometry (G transits) for the RV-first targets via DataLink, 50 IDs per request, CSV.
Resumable: one file per batch in .moonshot-local/rvfirst_gphot/."""
import os, sys, io, time, requests, pandas as pd
OUT = os.path.abspath('../../.moonshot-local/rvfirst_gphot'); os.makedirs(OUT, exist_ok=True)
ids = pd.read_csv(sys.argv[1]).source_id.astype('int64').tolist()
for b in range(0, len(ids), 50):
    fn = f'{OUT}/batch_{b // 50:03d}.zip'
    if os.path.exists(fn) and os.path.getsize(fn) > 1000: continue
    for attempt in range(3):
        try:
            r = requests.post('https://gea.esac.esa.int/data-server/data', data={'RETRIEVAL_TYPE': 'EPOCH_PHOTOMETRY', 'ID': ','.join(f'Gaia DR4 {i}' for i in ids[b:b + 50]),
                              'FORMAT': 'csv', 'RELEASE': 'Gaia DR4', 'DATA_STRUCTURE': 'DATAMODEL_STANDARD'}, timeout=300)
            if r.status_code == 200 and len(r.content) > 1000: open(fn, 'wb').write(r.content); print(b // 50, len(r.content), flush=True); break
            print(b // 50, 'status', r.status_code, len(r.content), r.text[:120].replace('\n', ' '), flush=True)
        except Exception as e: print(b // 50, 'err', str(e)[:80], flush=True)
        time.sleep(5)
print('done', flush=True)
