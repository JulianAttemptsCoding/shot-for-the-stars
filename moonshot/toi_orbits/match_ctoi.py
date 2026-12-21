"""Same as match.py but for community TOIs (CTOIs) that were never promoted to TOIs.
Writes data/ctoi_orbits.csv."""
import glob, numpy as np, pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
orb = pd.concat([pd.read_csv(f, dtype={'source_id': str}) for f in sorted(glob.glob('data/orb_*.csv'))], ignore_index=True)
c = pd.read_csv('../gaia_transits/data/ctoi.txt', sep='|', dtype=str)
c = c[c['Promoted to TOI'].fillna('').str.strip() == '']
num = lambda k: pd.to_numeric(c[k], errors='coerce').values
ra, de = num('RA'), num('Dec')
if np.nanmax(np.abs(ra)) <= 24 and ':' not in str(c['RA'].iloc[0]):
    pass
if ':' in str(c['RA'].iloc[0]):
    sc = SkyCoord(c['RA'].values, c['Dec'].values, unit=(u.hourangle, u.deg)); ra, de = sc.ra.deg, sc.dec.deg
pmra = np.nan_to_num(num('PM RA (mas/yr)')); pmde = np.nan_to_num(num('PM Dec (mas/yr)'))
ra = ra + pmra * 17.5 / 3.6e6 / np.cos(np.radians(de)); de = de + pmde * 17.5 / 3.6e6
ok = np.isfinite(ra) & np.isfinite(de)
ct = SkyCoord(ra[ok] * u.deg, de[ok] * u.deg); cc = c[ok].reset_index(drop=True)
co = SkyCoord(orb.ra.values * u.deg, orb.dec.values * u.deg)
idx, sep, _ = co.match_to_catalog_sky(ct)
rows = []
for i in np.where(sep.arcsec < 6)[0]:
    tic = cc['TIC ID'].iloc[idx[i]]
    for j in np.where(cc['TIC ID'].values == tic)[0]:
        P = pd.to_numeric(cc['Period (days)'].iloc[j], errors='coerce'); o = orb.iloc[i]
        if not (P > 0): continue
        r = o.period / P; q = min((0.5, 1, 2), key=lambda x: abs(r - x) / x)
        if abs(r - q) / q < 0.002:
            rows.append(dict(ctoi=cc['CTOI'].iloc[j], tic=tic, user_disp=cc['User Disposition'].iloc[j], tfop=cc['TFOPWG Disposition'].iloc[j],
                             source=cc['Discovery Data Source'].iloc[j], P=P, ratio_q=q, solution_type=o.solution_type, k1=o.k1, k1_err=o.k1_err,
                             e=o.eccentricity, significance=o.significance, sep=sep.arcsec[i], source_id=o.source_id))
m = pd.DataFrame(rows)
if len(m):
    f = 1.0361e-7 * m.k1 ** 3 * m.P * m.ratio_q * (1 - m.e.fillna(0) ** 2) ** 1.5
    m2 = np.cbrt(f)
    for _ in range(30): m2 = np.cbrt(f * (1 + m2) ** 2)
    m['m2_mjup_M1eq1'] = m2 * 1047.6
m.to_csv('data/ctoi_orbits.csv', index=False)
print('CTOIs not promoted', len(c), '| orbit matches', len(m))
pd.set_option('display.width', 220)
print(m.sort_values('m2_mjup_M1eq1')[['ctoi', 'user_disp', 'tfop', 'source', 'P', 'solution_type', 'k1', 'k1_err', 'm2_mjup_M1eq1']].to_string(index=False))
