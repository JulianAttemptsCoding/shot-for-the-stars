"""Transit-statistics test of Gaia DR4 brown-dwarf-mass SB1 orbits. If an orbit is real, the companion transits with
probability ~ R*/a, independent of its true mass, and a ~1 R_J body gives a ~1% dip that TESS turns into a TOI or CTOI
(TOIs of every disposition, including FP/EB, count). Observed = targets with a TOI/CTOI within 15" whose period
matches the Gaia period (ratio within 1% of 1, 2, 1/2, 3, 1/3). Expected = sum of R*/a over targets."""
import numpy as np, pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
S = pd.read_csv('targets.csv'); S['MG'] = S.phot_g_mean_mag + 5 * np.log10(S.parallax / 100)
S['dwarf'] = (S.MG > 3.0) & (S.radius_flame.fillna(1) < 1.6)
T = pd.read_csv('../gaia_transits/data/toi.txt', sep='|', low_memory=False); C = pd.read_csv('../gaia_transits/data/ctoi.txt', sep='|', low_memory=False)
tc = SkyCoord(T.RA.values, T.Dec.values, unit=(u.hourangle, u.deg)); cc = SkyCoord(C.RA.values * u.deg, C.Dec.values * u.deg)
cand = pd.concat([pd.DataFrame(dict(ra=tc.ra.deg, dec=tc.dec.deg, P=T['Period (days)'], name='TOI-' + T.TOI.astype(str), disp=T['TFOPWG Disposition'].fillna(T['TESS Disposition']))),
                  pd.DataFrame(dict(ra=cc.ra.deg, dec=cc.dec.deg, P=C['Period (days)'], name='CTOI-' + C.CTOI.astype(str), disp=C['TFOPWG Disposition']))], ignore_index=True)
kc = SkyCoord(cand.ra.values * u.deg, cand.dec.values * u.deg); sc = SkyCoord(S.ra.values * u.deg, S.dec.values * u.deg)
i_s, i_c, d2, _ = kc.search_around_sky(sc, 15 * u.arcsec)
def pmatch(pg, pt):
    if not np.isfinite(pt) or pt <= 0: return False
    return any(abs(pt / pg / n - 1) < 0.01 for n in (1, 2, 0.5, 3, 1 / 3))
S['tess_any'] = False; S['tess_pmatch'] = False; S['tess_name'] = ''; S['tess_P'] = np.nan; S['tess_disp'] = ''
for a, b in zip(i_s, i_c):
    S.loc[a, 'tess_any'] = True
    if pmatch(S.period[a], cand.P[b]): S.loc[a, ['tess_pmatch', 'tess_name', 'tess_P', 'tess_disp']] = [True, cand.name[b], cand.P[b], cand.disp[b]]
    elif not S.tess_pmatch[a]: S.loc[a, ['tess_name', 'tess_P', 'tess_disp']] = [cand.name[b], cand.P[b], cand.disp[b]]
R = S.radius_flame.fillna(1.0); M = S.mass_flame.fillna(1.0)
S['ptr'] = R / (215.03 * (M * (S.period / 365.25) ** 2) ** (1 / 3))
S['depth_1RJ'] = (0.10045 / R) ** 2
import os
if os.path.exists('transit_rate.csv'):   # keep quality and sector columns merged in later
    o=pd.read_csv('transit_rate.csv'); S=S.merge(o[['source_id']+[c for c in o if c not in S]],on='source_id',how='left')
S.to_csv('transit_rate.csv', index=False)
def row(g, lab):
    return dict(subset=lab, N=len(g), expected=round(g.ptr.sum(), 1), observed=int(g.tess_pmatch.sum()), any_tess_nearby=int(g.tess_any.sum()),
                ratio=round(g.tess_pmatch.sum() / max(g.ptr.sum(), 1e-9), 3))
out = []
for lab, g in [('all', S), ('dwarfs', S[S.dwarf]), ('giants/subgiants', S[~S.dwarf])]: out.append(row(g, lab))
D = S[S.dwarf]
for lo, hi in [(10, 12), (12, 15), (15, 20), (20, 40), (40, 1e9)]: out.append(row(D[D.significance.between(lo, hi, inclusive='left')], f'dwarfs sig {lo}-{hi:g}'))
for lo, hi in [(0.5, 1), (1, 2), (2, 4), (4, 10)]: out.append(row(D[D.period.between(lo, hi, inclusive='left')], f'dwarfs P {lo}-{hi} d'))
for lo, hi in [(0, 5), (5, 10), (10, 16)]: out.append(row(D[D.k1.between(lo, hi, inclusive='left')], f'dwarfs K {lo}-{hi} km/s'))
pd.set_option('display.width', 200); print(pd.DataFrame(out).to_string(index=False))
print(S[S.tess_pmatch][['source_id', 'phot_g_mean_mag', 'period', 'tess_P', 'k1', 'm2', 'significance', 'dwarf', 'tess_name', 'tess_disp']].round(3).to_string(index=False))
print('nearby TESS candidates with non-matching period:', (S.tess_any & ~S.tess_pmatch).sum())
