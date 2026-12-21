"""Positive control for the transit test: the same TOI/CTOI cross-match (15", period within 1% incl. x2, x3) applied to
all dwarf SB1 orbits (any mass), by period and m2 sin i. Shows how often TESS candidates match Gaia SB1 periods when
the orbits are stellar, i.e. that short-period matches are found when they exist."""
import numpy as np, pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
d = pd.read_csv('sb1_all_3to10.csv').merge(pd.read_csv('sb1_all_radec.csv'), on='source_id')
T = pd.read_csv('../gaia_transits/data/toi.txt', sep='|', low_memory=False); C = pd.read_csv('../gaia_transits/data/ctoi.txt', sep='|', low_memory=False)
tc = SkyCoord(T.RA.values, T.Dec.values, unit=(u.hourangle, u.deg))
cand = pd.DataFrame(dict(ra=np.r_[tc.ra.deg, C.RA.values], dec=np.r_[tc.dec.deg, C.Dec.values], P=np.r_[T['Period (days)'].values, C['Period (days)'].values]))
i_s, i_c, _, _ = SkyCoord(cand.ra.values * u.deg, cand.dec.values * u.deg).search_around_sky(SkyCoord(d.ra.values * u.deg, d.dec.values * u.deg), 15 * u.arcsec)
d['pm'] = False
for a, b in zip(i_s, i_c):
    pt, pg = cand.P[b], d.period.iloc[a]
    if np.isfinite(pt) and pt > 0 and any(abs(pt / pg / n - 1) < 0.01 for n in (1, 2, 0.5, 3, 1 / 3)): d.iloc[a, d.columns.get_loc('pm')] = True
R = d.radius_flame.fillna(1.0); M = d.mass_flame.fillna(1.0); d['ptr'] = R / (215.03 * (M * (d.period / 365.25) ** 2) ** (1 / 3))
rows = []
for plab, pm in [('P<2', d.period < 2), ('P 3-10', d.period >= 3)]:
    for mlab, mm in [('13-80 MJ', d.m2sini.between(13, 80)), ('80-150 MJ', d.m2sini.between(80, 150)), ('150-300 MJ', d.m2sini.between(150, 300)), ('>300 MJ', d.m2sini > 300)]:
        x = d[pm & mm]; rows.append(dict(P=plab, m2sini=mlab, N=len(x), sum_ptr=round(x.ptr.sum(), 1), tess_period_matches=int(x.pm.sum()), ratio=round(x.pm.sum() / max(x.ptr.sum(), 1e-9), 3)))
print(pd.DataFrame(rows).to_string(index=False))
