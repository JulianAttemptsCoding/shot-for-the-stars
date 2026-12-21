"""Kepler EB catalogue (Kirk+2016, VizieR J/AJ/151/68) x Gaia DR4 gaia_source (6") x nss_two_body_orbit (SB1/SB2/combined).
Writes data/eb_gaia_orbits.csv."""
import warnings, numpy as np, pandas as pd
warnings.filterwarnings('ignore')
from astropy.table import Table
from astroquery.gaia import Gaia
k = pd.read_csv('data/kirk2016.csv')
for c in ['Per', 'BJD0', 'Kpmag', 'Morph', '_RA', '_DE']: k[c] = pd.to_numeric(k[c], errors='coerce')
k = k[(k.Kpmag < 15) & k.Per.between(0.3, 300)].copy(); k['name'] = 'KIC' + k.KIC.astype(str).str.strip()
Table.from_pandas(k[['name', '_RA', '_DE']].rename(columns={'_RA': 'ra', '_DE': 'dec'})).write('data/pts.xml', format='votable', overwrite=True)
q = """SELECT p.name, g.source_id, g.phot_g_mean_mag, g.bp_rp, g.parallax, DISTANCE(POINT(p.ra, p.dec), POINT(g.ra, g.dec))*3600 AS sep,
 o.solution_type, o.period, o.period_error, o.eccentricity, o.eccentricity_error, o.semi_amplitude_primary AS k1, o.semi_amplitude_primary_error AS k1_err,
 o.semi_amplitude_secondary AS k2, o.t_periastron, o.t_periastron_error, o.arg_periastron, o.arg_periastron_error, o.significance
FROM tap_upload.pts AS p JOIN gaiadr4.gaia_source AS g ON 1 = CONTAINS(POINT(p.ra, p.dec), CIRCLE(g.ra, g.dec, 6.0/3600))
JOIN gaiadr4.nss_two_body_orbit AS o ON o.source_id = g.source_id WHERE o.solution_type LIKE '%SB%'"""
d = Gaia.launch_job_async(q, upload_resource='data/pts.xml', upload_table_name='pts').get_results().to_pandas()
d = d.merge(k[['name', 'Per', 'e_Per', 'BJD0', 'Morph', 'Kpmag', 'Teff']], on='name')
d = d[(d.phot_g_mean_mag - d.Kpmag).abs() < 1.5].sort_values('sep').drop_duplicates(['name', 'solution_type'])
d.to_csv('data/eb_gaia_orbits.csv', index=False)
print('EBs Kp<15', len(k), '| with Gaia SB orbit', d.name.nunique(), d.solution_type.value_counts().to_dict())
