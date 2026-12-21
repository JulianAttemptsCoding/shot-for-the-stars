"""Cross-match Gaia DR4 planetary-transit candidates with TESS TOIs and CTOIs.

Inputs (data/): gaia_dr4_transits.csv (Gaia archive), toi.txt and ctoi.txt (ExoFOP pipe files).
Output: data/xmatch.csv with nearest TOI/CTOI within 21 arcsec (one TESS pixel) and period ratio.
"""
import numpy as np, pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u

D = 'data/'
g = pd.read_csv(D + 'gaia_dr4_transits.csv', dtype={'source_id': str})
toi = pd.read_csv(D + 'toi.txt', sep='|', dtype=str)
ctoi = pd.read_csv(D + 'ctoi.txt', sep='|', dtype=str)

def coords(df, ra, dec):
    r, d = df[ra].astype(str), df[dec].astype(str)
    if r.str.contains(':').any():
        return SkyCoord(r.values, d.values, unit=(u.hourangle, u.deg))
    return SkyCoord(r.astype(float).values * u.deg, d.astype(float).values * u.deg)

cg = SkyCoord(g.ra.values * u.deg, g.dec.values * u.deg)
for name, df, idcol in [('toi', toi, 'TOI'), ('ctoi', ctoi, 'CTOI')]:
    c = coords(df, 'RA', 'Dec')
    idx, sep, _ = cg.match_to_catalog_sky(c)
    g[name] = df[idcol].values[idx]
    g[name + '_sep'] = sep.arcsec
    g[name + '_tic'] = df['TIC ID'].values[idx]
    per = pd.to_numeric(df['Period (days)'], errors='coerce').values[idx]
    g[name + '_period'] = per
    g[name + '_disp'] = df['TFOPWG Disposition'].values[idx]
    g.loc[g[name + '_sep'] > 21, [name, name + '_tic', name + '_period', name + '_disp']] = np.nan

g['known'] = g.toi.notna() | g.ctoi.notna()
g.to_csv(D + 'xmatch.csv', index=False)
print('candidates', len(g), 'with TOI', g.toi.notna().sum(), 'with CTOI only', (g.ctoi.notna() & g.toi.isna()).sum(),
      'unmatched', (~g.known).sum())
m = g[g.toi.notna()]
ratio = m.toi_period / m.transit_period
print('TOI period ratio (TOI/Gaia) quantiles', ratio.quantile([.1, .25, .5, .75, .9]).round(3).to_dict())
print('TOI dispositions', m.toi_disp.value_counts(dropna=False).to_dict())
