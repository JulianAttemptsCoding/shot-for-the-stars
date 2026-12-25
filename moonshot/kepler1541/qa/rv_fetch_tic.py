"""TIC v8.2 rows (MAST API) for the six stars: mass, radius, Teff, distance and the 2MASS Ks magnitude. Written to rv_tic.csv."""
import json, requests, pandas as pd
RD = {'Kepler-1541': (283.787, 48.0296), 'TOI-5761': (47.4172, 75.0476), 'TOI-5307': (15.8866, 9.91391), 'TOI-6493': (112.981, -49.134), 'CTOI-290048573': (319.189, -25.7872), 'TIC-238067278': (104.296, -51.9104)}
GAIA = {'Kepler-1541': 2131643641112197888, 'TOI-5761': 548058859427458688, 'TOI-5307': 2581395161599229952, 'TOI-6493': 5505926113861515392, 'CTOI-290048573': 6803255276634099456, 'TIC-238067278': 5504808387274770944}
rows = []
for k, (ra, de) in RD.items():
    q = dict(service='Mast.Catalogs.Tic.Cone', params=dict(ra=ra, dec=de, radius=0.006), format='json', pagesize=50, page=1)
    r = requests.post('https://mast.stsci.edu/api/v0/invoke', data={'request': json.dumps(q)}, headers={'User-Agent': 'python-requests'}, timeout=120).json()['data']
    m = [x for x in r if str(x.get('GAIA')) == str(GAIA[k])] or sorted(r, key=lambda x: (x.get('Tmag') or 99))[:1]; x = m[0]
    rows.append(dict(system=k, **{c: x.get(c) for c in ('ID', 'GAIA', 'Tmag', 'Teff', 'e_Teff', 'rad', 'e_rad', 'mass', 'e_mass', 'd', 'e_d', 'Jmag', 'e_Jmag', 'Hmag', 'e_Hmag', 'Kmag', 'e_Kmag', 'logg', 'lumclass', 'splists', 'KIC', 'ebv', 'dstArcSec')}))
d = pd.DataFrame(rows); d.to_csv('rv_tic.csv', index=False); pd.set_option('display.width', 250); pd.set_option('display.max_columns', 40); print(d.to_string())
