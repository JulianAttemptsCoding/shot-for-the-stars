"""Narrow circular Gaia DR4 SB1 orbits to hidden-WD candidates: FGK main-sequence primary (rough mass from M_G),
minimum companion mass 0.45-1.3 Msun (solve f(M) = M2^3 sin^3 i / (M1+M2)^2 at i = 90 deg)."""
import pandas as pd, numpy as np
from scipy.optimize import brentq
s = pd.read_csv('data/sb1_circular.csv')
s = s[(s.parallax > 1) & (s.ruwe < 10)].copy()
s['MG'] = s.phot_g_mean_mag + 5 * np.log10(s.parallax / 100)
ms = (s.bp_rp.between(0.55, 1.6)) & (s.MG.between(2.0, 7.5)) & (s.MG > 3.2 * s.bp_rp - 0.5)   # rough dwarf sequence, drop giants
s = s[ms].copy()
s['M1'] = np.interp(s.MG, [2.0, 3.0, 4.0, 4.7, 5.5, 6.3, 7.5], [1.6, 1.35, 1.15, 1.0, 0.88, 0.78, 0.62])
s['fm'] = 1.0361e-7 * s.k1 ** 3 * s.period * (1 - s.eccentricity ** 2) ** 1.5
s['m2min'] = [brentq(lambda m2: m2 ** 3 / (m1 + m2) ** 2 - f, 1e-4, 50) for m1, f in zip(s.M1, s.fm)]
c = s[s.m2min.between(0.45, 1.3) & s.period.between(1, 30) & (s.significance > 20)]
print('FGK dwarfs', len(s), '| m2min 0.45-1.3, P 1-30 d, sig > 20:', len(c), '| m2min > M1 (MS companion would outshine):', (c.m2min > c.M1).sum())
c.to_csv('data/hidden_wd_targets.csv', index=False)
print(c[['period', 'k1', 'M1', 'm2min', 'phot_g_mean_mag']].describe().round(2).to_string())
