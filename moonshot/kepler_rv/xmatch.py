"""Position cross-match of Kepler KOIs (Kp < 14) and K2 candidates to Gaia DR4 all_source_rvs (TAP upload, 6 arcsec, brightest-near rule).
-> data/hosts_gaia.csv"""
import io, warnings, numpy as np, pandas as pd
warnings.filterwarnings('ignore')
from astropy.table import Table
from astroquery.gaia import Gaia
k = pd.read_csv('data/koi.csv'); k2 = pd.read_csv('data/k2.csv'); k2 = k2[k2.default_flag == 1]
pts = pd.concat([pd.DataFrame(dict(name=k.kepoi_name, ra=k.ra, dec=k.dec)), pd.DataFrame(dict(name=k2.pl_name, ra=k2.ra, dec=k2.dec))])
mag = pd.concat([pd.DataFrame(dict(name=k.kepoi_name, mag=k.koi_kepmag)), pd.DataFrame(dict(name=k2.pl_name, mag=k2.sy_kepmag.fillna(k2.sy_gaiamag)))])
pts = pts.dropna().drop_duplicates('name').reset_index(drop=True)
t = Table.from_pandas(pts); t.write('data/pts.xml', format='votable', overwrite=True)
q = """SELECT p.name, g.source_id, g.phot_g_mean_mag, r.rv_nb_transits, r.grvs_mag,
       DISTANCE(POINT(p.ra, p.dec), POINT(g.ra, g.dec)) * 3600 AS sep
FROM tap_upload.pts AS p
JOIN gaiadr4.gaia_source AS g ON 1 = CONTAINS(POINT(p.ra, p.dec), CIRCLE(g.ra, g.dec, 6.0/3600))
LEFT JOIN gaiadr4.all_source_rvs AS r ON r.source_id = g.source_id"""
j = Gaia.launch_job_async(q, upload_resource='data/pts.xml', upload_table_name='pts')  # sync jobs truncate at 2,000 rows
d = j.get_results().to_pandas()
d = d.merge(mag.drop_duplicates('name'), on='name', how='left')
d = d[d.mag.isna() | ((d.phot_g_mean_mag - d.mag).abs() < 1.5)]  # magnitude-consistent (Kp ~ G) where a magnitude exists
d = d.sort_values('sep').drop_duplicates('name')       # then nearest (catalogue positions are J2000; Gaia DR4 is J2017.5)
d.to_csv('data/hosts_gaia.csv', index=False)
print('points', len(pts), '| matched', len(d), '| with >= 6 RV transits', (d.rv_nb_transits >= 6).sum())
