"""Gaia IDs and Gaia DR4 RV summary statistics for every TOI host.
TIC -> GAIA (DR2) id via MAST (batches of 500), then gaiadr4.all_source_rvs (IN lists of 900 ids).
Writes data/toi_gaia_rvs.csv."""
import io, warnings, numpy as np, pandas as pd, requests
warnings.filterwarnings('ignore')
from astroquery.mast import Catalogs
toi = pd.read_csv('../gaia_transits/data/toi.txt', sep='|', dtype=str)
tics = sorted(set(toi['TIC ID']))
out = []
for i in range(0, len(tics), 500):
    r = Catalogs.query_criteria(catalog='Tic', ID=[int(x) for x in tics[i:i + 500]]).to_pandas()
    out.append(r[['ID', 'GAIA', 'Tmag', 'Teff', 'mass', 'rad']]); print('tic', i, flush=True)
t = pd.concat(out).rename(columns={'ID': 'tic', 'GAIA': 'gaia'}); t['tic'] = t.tic.astype(str)
t = t[t.gaia.notna() & (t.gaia.astype(str) != '')]; t['gaia'] = t.gaia.astype(str).str.split('.').str[0]
cols = 'source_id, rv_nb_transits, radial_velocity_single_error, rv_chisq_pvalue, rv_amplitude_robust, rv_renormalised_gof, rv_template_teff, grvs_mag'
rows = []
ids = list(t.gaia)
for i in range(0, len(ids), 900):
    q = f"SELECT {cols} FROM gaiadr4.all_source_rvs WHERE source_id IN ({','.join(ids[i:i + 900])})"
    r = requests.post('https://gea.esac.esa.int/tap-server/tap/sync', data=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=q), timeout=300)
    rows.append(pd.read_csv(io.StringIO(r.text), dtype={'source_id': str})); print('rvs', i, len(rows[-1]), flush=True)
g = pd.concat(rows)
m = t.merge(g, left_on='gaia', right_on='source_id', how='left')
m.to_csv('data/toi_gaia_rvs.csv', index=False)
print('TICs', len(tics), '| with Gaia id', len(t), '| in all_source_rvs', m.source_id.notna().sum(), '| rv_nb_transits>=6', (m.rv_nb_transits >= 6).sum())
