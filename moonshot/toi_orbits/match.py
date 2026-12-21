"""Match every TESS Object of Interest (TOI) to Gaia DR4 spectroscopic orbits (nss_two_body_orbit,
SB1/SB2/AstroSpectro/EclipsingSpectro/ScanAngle solutions with P < 100 d).

A match needs (i) the Gaia source within 6 arcsec of the TOI position propagated to J2017.5 with the
TOI proper motion, and (ii) the Gaia orbital period equal to the TOI period, or 2x / 0.5x it, within
0.2% (an eclipsing binary flagged at half its true period shows up as 2x). With the transit fixing
i ~ 90 deg, the companion mass m2 comes from the mass function and the TOI stellar mass
(1 Msun if missing). sigma_m2 propagates the K1 error only.

Inputs: data/orb_*.csv (Gaia DR4 TAP, see README), ../gaia_transits/data/toi.txt (ExoFOP TOI table).
Output: data/toi_orbits.csv and a printed summary.
"""
import glob
import numpy as np, pandas as pd

orb = pd.concat([pd.read_csv(f, dtype={'source_id': str}) for f in sorted(glob.glob('data/orb_*.csv'))], ignore_index=True)
orb = orb[orb.source_id.str.isdigit()]
for c in ['period', 'eccentricity', 'k1', 'k1_err', 'k2', 'significance', 'ra', 'dec', 'pmra', 'pmdec', 'gmag']:
    orb[c] = pd.to_numeric(orb[c], errors='coerce')
toi = pd.read_csv('../gaia_transits/data/toi.txt', sep='|', dtype=str)
num = lambda c: pd.to_numeric(toi[c], errors='coerce')
from astropy.coordinates import SkyCoord
import astropy.units as u
c0 = SkyCoord(toi['RA'].values, toi['Dec'].values, unit=(u.hourangle, u.deg))
dt = 17.5  # TOI positions are J2000 at epoch 2000; Gaia DR4 positions are at J2017.5 (assumption; 6" radius absorbs it)
pmra = num('PM RA (mas/yr)').fillna(0).values; pmde = num('PM Dec (mas/yr)').fillna(0).values
ra = c0.ra.deg + pmra * dt / 3.6e6 / np.cos(np.radians(c0.dec.deg)); de = c0.dec.deg + pmde * dt / 3.6e6
ct = SkyCoord(ra * u.deg, de * u.deg); co = SkyCoord(orb.ra.values * u.deg, orb.dec.values * u.deg)
idx, sep, _ = co.match_to_catalog_sky(ct)  # nearest TOI for each orbit
# a star can host several TOIs: test every TOI of the nearest TIC
cand = []
tic_of = toi['TIC ID'].values
for i in np.where(sep.arcsec < 6)[0]:
    for j in np.where(tic_of == tic_of[idx[i]])[0]:
        cand.append((i, j, sep.arcsec[i]))
rows = []
for i, j, s in cand:
    o = orb.iloc[i]; P = float(toi['Period (days)'].iloc[j]) if toi['Period (days)'].iloc[j] else np.nan
    if not np.isfinite(P) or P <= 0:
        continue
    r = o.period / P
    best = min((0.5, 1, 2), key=lambda q: abs(r - q) / q)
    rows.append(dict(toi=toi['TOI'].iloc[j], tic=tic_of[j], tfop=toi['TFOPWG Disposition'].iloc[j], tess=toi['TESS Disposition'].iloc[j],
                     planet=toi['Planet Name'].iloc[j], P_toi=P, depth_ppm=num('Depth (ppm)').iloc[j], rp_re=num('Planet Radius (R_Earth)').iloc[j],
                     mstar=num('Stellar Mass (M_Sun)').iloc[j], rstar=num('Stellar Radius (R_Sun)').iloc[j], teff=num('Stellar Eff Temp (K)').iloc[j],
                     tmag=num('TESS Mag').iloc[j], comments=toi['Comments'].iloc[j], sep=s, source_id=o.source_id, solution_type=o.solution_type,
                     P_gaia=o.period, ratio=r, ratio_q=best, match=abs(r - best) / best < 0.002, e=o.eccentricity, k1=o.k1, k1_err=o.k1_err,
                     k2=o.k2, significance=o.significance, gmag=o.gmag))
m = pd.DataFrame(rows)
M1 = m.mstar.where(m.mstar > 0, 1.0)
Porb = m.P_gaia  # the orbital period Gaia fitted
f = 1.0361e-7 * m.k1 ** 3 * Porb * (1 - m.e.fillna(0) ** 2) ** 1.5
def solve(f):
    m2 = np.cbrt(f * M1 ** 2)
    for _ in range(30):
        m2 = np.cbrt(f * (M1 + m2) ** 2)
    return m2
m2 = solve(f); m2hi = solve(1.0361e-7 * (m.k1 + m.k1_err) ** 3 * Porb * (1 - m.e.fillna(0) ** 2) ** 1.5)
m['m2_mjup'] = m2 * 1047.6; m['m2_err_mjup'] = (m2hi - m2) * 1047.6
m['cls'] = np.select([m.solution_type.str.contains('SB2'), m.m2_mjup < 13, m.m2_mjup < 80], ['SB2 (two-lined: stellar)', 'planet-mass', 'brown-dwarf-mass'], 'stellar-mass')
m = m.sort_values(['match', 'm2_mjup'], ascending=[False, True])
m.to_csv('data/toi_orbits.csv', index=False)
mm = m[m.match]
print('orbits', len(orb), '| TOI-orbit pairs within 6"', len(m), '| period matches', len(mm), '| unique TOIs', mm.toi.nunique())
print(pd.crosstab(mm.cls, mm.tfop.fillna('none')))
pd.set_option('display.width', 250); pd.set_option('display.max_colwidth', 40)
print(mm[['toi', 'tic', 'tfop', 'planet', 'P_toi', 'ratio_q', 'solution_type', 'k1', 'k1_err', 'e', 'mstar', 'm2_mjup', 'm2_err_mjup', 'rp_re', 'significance']].head(60).to_string(index=False))
