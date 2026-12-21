"""Companion masses for Gaia DR4 orbits of TOI hosts; flag outer (non-transiting) companions -> data/outer.csv"""
import numpy as np, pandas as pd
d = pd.read_csv('data/host_orbits.csv', dtype={'source_id': str})
ids = pd.read_csv('../toi_orbits/data/toi_gaia_rvs.csv', dtype={'gaia': str, 'tic': str})[['tic', 'gaia']]
toi = pd.read_csv('../gaia_transits/data/toi.txt', sep='|', dtype=str)
num = lambda c: pd.to_numeric(toi[c], errors='coerce')
t = pd.DataFrame(dict(toi=toi['TOI'], tic=toi['TIC ID'], tfop=toi['TFOPWG Disposition'], P_toi=num('Period (days)'),
                      mstar=num('Stellar Mass (M_Sun)'), rp_re=num('Planet Radius (R_Earth)'), tmag=num('TESS Mag')))
t = t.merge(ids, on='tic', how='left')
# one row per host with all its TOIs listed
h = t.groupby('gaia').agg(tois=('toi', lambda s: ';'.join(s)), tfop=('tfop', lambda s: ';'.join(s.fillna('?'))),
                          P_tois=('P_toi', lambda s: ';'.join(f'{x:.3f}' for x in s)), Pmax=('P_toi', 'max'),
                          mstar=('mstar', 'median'), tic=('tic', 'first')).reset_index()
d = d.merge(h, left_on='source_id', right_on='gaia', how='left')
M1 = d.mstar.where(d.mstar > 0, 1.0)
# photocentre semi-major axis a0 (mas) from Thiele-Innes constants
A, B, F, G = d.a_thiele_innes, d.b_thiele_innes, d.f_thiele_innes, d.g_thiele_innes
u = (A**2 + B**2 + F**2 + G**2) / 2; v = A * G - B * F
a0 = np.sqrt(u + np.sqrt(np.clip(u**2 - v**2, 0, None)))
d['a0_mas'] = np.where(np.isfinite(a0), a0, d.semi_major_axis)
Pyr = d.period / 365.25
a1_au = d.a0_mas / d.parallax                       # dark-companion assumption (photocentre = primary)
def m2_astrom(a1, M1, Pyr):
    m2 = np.full_like(a1, 0.001)
    for _ in range(60):
        m2 = a1 * (M1 + m2) ** (2 / 3) / Pyr ** (2 / 3)
    return m2
d['m2_astrom_mjup'] = m2_astrom(a1_au.values, M1.values, Pyr.values) * 1047.6
# spectroscopic minimum mass where K1 exists
fm = 1.0361e-7 * d.semi_amplitude_primary ** 3 * d.period * (1 - d.eccentricity.fillna(0) ** 2) ** 1.5
m2 = np.cbrt(fm * M1 ** 2)
for _ in range(40): m2 = np.cbrt(fm * (M1 + m2) ** 2)
d['m2sini_mjup'] = m2 * 1047.6
d['m2_mjup'] = np.where(d.solution_type.str.contains('Orbital|AstroSpectro'), d.m2_astrom_mjup, d.m2sini_mjup)
d['P_ratio'] = d.period / d.Pmax
d['outer'] = d.P_ratio > 3
d['cls'] = pd.cut(d.m2_mjup, [0, 13, 80, 1e9], labels=['planet', 'BD', 'star'])
keep = ['source_id', 'tic', 'tois', 'tfop', 'P_tois', 'solution_type', 'period', 'period_error', 'eccentricity', 'inclination', 'significance',
        'a0_mas', 'parallax', 'semi_amplitude_primary', 'mstar', 'm2_mjup', 'P_ratio', 'outer', 'cls', 'flags', 'gof']
d = d[[c for c in keep if c in d.columns]].sort_values('m2_mjup')
d.to_csv('data/outer.csv', index=False)
o = d[d.outer]
print('orbits', len(d), '| outer (P > 3 x longest TOI period)', len(o))
print(pd.crosstab(o.cls, o.solution_type))
print(o[o.cls != 'star'][['tois', 'tfop', 'P_tois', 'solution_type', 'period', 'eccentricity', 'inclination', 'significance', 'a0_mas', 'm2_mjup']].round(3).to_string(index=False))
