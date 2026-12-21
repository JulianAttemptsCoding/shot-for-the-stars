"""Rank Gaia DR4 transit candidates after the TESS tests.

Joins xmatch.csv, results.csv (analyze.py) and ephem.csv (ephem_test.py) and adds TIC stellar
radius for survivors. A lead must have: role target, no Kepler/K2 planet match, best fixed-ephemeris
p <= PMAX at some alias ratio, |odd-even| < 3 sigma and secondary < 3 sigma at the analysed period,
and implied radius (Gaia depth, TIC R*) below RPMAX Earth radii.
Writes data/leads.csv.
"""
import numpy as np, pandas as pd, warnings
warnings.filterwarnings('ignore')
PMAX, RPMAX = 0.01, 25.0
x = pd.read_csv('data/xmatch.csv', dtype={'source_id': str})
r = pd.read_csv('data/results.csv', dtype={'source_id': str, 'tic': str})
e = pd.read_csv('data/ephem.csv', dtype={'source_id': str})
pc = [c for c in e.columns if c.startswith('p_')]
e['p_best'] = e[pc].min(axis=1)
e['ratio_best'] = e[pc].idxmin(axis=1).str[2:].astype(float)
e['p_1'] = e.get('p_1.000')
d = x.merge(r, on='source_id', how='inner').merge(e[['source_id', 'p_best', 'ratio_best', 'p_1']], on='source_id', how='left')
d = d[(d.role == 'target') & (d.status == 'ok')]
print('targets analysed', len(d), '| p_best<=0.01:', int((d.p_best <= PMAX).sum()), '| p_1<=0.01:', int((d.p_1 <= PMAX).sum()))
L = d[(d.p_best <= PMAX) & d.pl_name.isna()].copy()
L['eb_flags'] = ((L.oe_sig >= 3).astype(int) + (L.sec_sig >= 3).astype(int))
print('after Kepler/K2 exclusion', len(L), '| without odd/even or secondary flags', int((L.eb_flags == 0).sum()))
try:
    from astroquery.mast import Catalogs
    tic = Catalogs.query_criteria(catalog='Tic', ID=[int(t) for t in L.tic.dropna().unique()]).to_pandas()
    tic['ID'] = tic.ID.astype(str)
    L = L.merge(tic[['ID', 'rad', 'Teff', 'mass', 'Tmag', 'contratio']].rename(columns={'ID': 'tic'}), on='tic', how='left')
except Exception as ex:
    print('TIC query failed', ex)
L['rp_gaia_re'] = np.sqrt(L.depth_gaia) * L.rad * 109.1
L['rp_tess_re'] = np.sqrt(L.depth_tess.clip(lower=0)) * L.rad * 109.1
L['lead'] = (L.eb_flags == 0) & ~(L.rp_gaia_re > RPMAX)
cols = ['source_id', 'tic', 'G', 'Tmag', 'Teff', 'rad', 'author', 'nsect', 'P_gaia', 'ratio_best', 'p_best', 'p_1', 'depth_gaia', 'depth_tess',
        'oe_sig', 'sec_sig', 'rp_gaia_re', 'rp_tess_re', 'ruwe', 'lead']
L = L.sort_values(['lead', 'p_best', 'rp_gaia_re'], ascending=[False, True, True])
L[cols].to_csv('data/leads.csv', index=False)
pd.set_option('display.width', 250)
print(L[cols].round(3).to_string(index=False))
