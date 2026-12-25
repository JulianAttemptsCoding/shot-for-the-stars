"""Is the barycentric (light-travel) correction already inside obs_time_rv? Compare with the on-board CCD times (ns) of the same transits.
model: obs_time_rv[ns] - OBMT = const + drift*(OBMT) + s * obs_time_bary_corr.  s = 1: already corrected; s = 0: not corrected.
Also checks obs_time_bary_corr itself against an independent Roemer delay for a geocentric observer (astropy), Gaia is 1.5e6 km = 5 s away.
usage: python rv_time_test.py <rvs_transit_description csv>"""
import sys, re, numpy as np, pandas as pd
from astropy.time import Time; from astropy.coordinates import SkyCoord, get_body_barycentric; import astropy.units as u, astropy.constants as C
from rv_data import load, SYS
o = pd.read_csv(sys.argv[1]); o['obmt'] = o.ccd_obs_times.map(lambda s: np.mean([int(x) for x in re.findall(r'\d+', s)]))
RADEC = {'TOI-5761': (47.4172, 75.0476), 'CTOI-290048573': (319.189, -25.7872), 'TIC-238067278': (104.296, -51.9104)}
for k in RADEC:
    d = load(k, True).merge(o[['source_id', 'transit_id', 'obmt']], on=['source_id', 'transit_id'])
    x = d.obs_time_rv.values * 86400. - d.obmt.values / 1e9; b = d.obs_time_bary_corr.values / 1e9; t = d.obs_time_rv.values
    A = np.c_[np.ones(len(d)), (t - t.mean()) / 1000, b]; c, *_ = np.linalg.lstsq(A, x - x.mean(), rcond=None); r = x - x.mean() - A @ c
    tt = Time(d.bjd.values, format='jd', scale='tcb'); n = SkyCoord(*RADEC[k], unit='deg').cartesian.xyz.value
    e = get_body_barycentric('earth', tt.tdb).xyz.to_value(u.m); roem = (n[:, None] * e).sum(0) / C.c.value
    print(f'{k:15s} n={len(d):2d}  slope on bary_corr s = {c[2]:.5f}  rms residual {r.std():.3f} s, bary_corr range {b.min():.0f}..{b.max():.0f} s; bary_corr - geocentric Roemer delay: mean {np.mean(b - roem):.1f} s, max |diff| {np.abs(b - roem).max():.1f} s')
t = Time(2457900., format='jd', scale='tcb'); print('TCB - TDB at JD 2457900: %.1f s' % ((t.jd1 - t.tdb.jd1 + t.jd2 - t.tdb.jd2) * 86400))
