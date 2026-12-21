"""All Gaia DR4 NSS two-body orbits (any period, any solution type) for TOI host stars -> data/host_orbits.csv"""
import requests, pandas as pd, io, time, os
os.makedirs('data', exist_ok=True)
ids = pd.read_csv('../toi_orbits/data/toi_gaia_rvs.csv', dtype={'gaia': str}).gaia.dropna().unique().tolist()
URL = 'https://gea.esac.esa.int/tap-server/tap/sync'
out = []
for i in range(0, len(ids), 400):
    q = ('SELECT * FROM gaiadr4.nss_two_body_orbit WHERE source_id IN (' + ','.join(ids[i:i + 400]) + ')')
    for a in range(3):
        try:
            r = requests.post(URL, data=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=q), timeout=300); r.raise_for_status()
            d = pd.read_csv(io.StringIO(r.text), dtype={'source_id': str}); break
        except Exception as e:
            print('retry', i, e); time.sleep(10)
    out.append(d); print(i, len(d), flush=True)
pd.concat(out).to_csv('data/host_orbits.csv', index=False)
