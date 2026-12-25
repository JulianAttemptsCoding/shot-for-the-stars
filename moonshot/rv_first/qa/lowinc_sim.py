"""If every P < 2 d, 13-80 M_J dwarf orbit were a real stellar binary seen at low inclination, how many would the TESS phase test have confirmed?
1. RV error per transit as a function of G and rotation, measured on the Gaia sample itself (rv_mean_of_errors_robust against template v sin i).
2. Binaries: primaries, magnitudes, transit numbers and periods drawn from the real > 150 M_J, P < 2 d sample; companion masses from three laws
   (flat in M2, 1/M2, and flat with a brown-dwarf desert) between 0.013 Msun and M1; isotropic; synchronous rotation, v sin i = 50.6 R sin i / P.
3. Keep K / sigma_K > 10 and 13 < m2 sin i < 80 M_J -> distribution of sin i; with and without the rotation effect.
4. Put that distribution through the noise and phase error of each of our TESS stars -> expected number of locked signals (> 4 sigma, within 45 deg).
usage: python lowinc_sim.py sample.csv res_targets.csv"""
import sys, numpy as np, pandas as pd
G = pd.read_csv(sys.argv[1]); R = pd.read_csv(sys.argv[2]); rng = np.random.default_rng(7); MJ = 1047.57
g = G[(G.significance > 5) & G.rv_mean_of_errors_robust.gt(0) & G.rv_template_vsini.notna()].copy(); g['Gb'] = pd.cut(g.phot_g_mean_mag, [0, 9, 10, 10.75, 11.5, 12, 12.5, 13, 13.5]); g['vb'] = pd.cut(g.rv_template_vsini, [-1, 5, 15, 25, 35, 45, 55, 70, 90, 400])
t = g.pivot_table(index='Gb', columns='vb', values='rv_mean_of_errors_robust', aggfunc='median', observed=False); n = g.pivot_table(index='Gb', columns='vb', values='source_id', aggfunc='count', observed=False)
print('median RV error (km/s) by G and template v sin i'); print(t.round(1).to_string()); vg = np.array([0, 10, 20, 30, 40, 50, 62, 80, 120]); Gg = np.array([8.5, 9.5, 10.4, 11.1, 11.75, 12.25, 12.75, 13.25]); L = np.log(t.where(n >= 8).interpolate(axis=1, limit_direction='both').interpolate(axis=0, limit_direction='both').values)
from scipy.interpolate import RegularGridInterpolator as RGI
serr = RGI((Gg, vg), L, bounds_error=False, fill_value=None)
p = G[(G.period < 2) & (G.period > .5) & (G.significance > 10) & (G.m2sini > 150)]; N = 200000
def sim(law, rot=True):
    k = rng.integers(0, len(p), N); M1, R1, P, Gm, n_ = (p[c].values[k] for c in ('m1', 'r1', 'period', 'phot_g_mean_mag', 'n')); u = rng.random(N); lo = 0.0124
    M2 = lo + u * (M1 - lo) if law != '1/M2' else lo * (M1 / lo) ** u
    keep = np.ones(N, bool) if law != 'flat+desert' else (M2 > 0.08); si = np.sqrt(1 - rng.random(N) ** 2); K = 212.9 * M2 * si / ((M1 + M2) ** (2 / 3) * P ** (1 / 3)); v = 50.6 * R1 * si / P * rot
    s = np.exp(serr(np.c_[np.clip(Gm, 8.5, 13.25), np.clip(v, 0, 120)])); f = 1.0361e-7 * K ** 3 * P; m = np.cbrt(f * M1 ** 2)
    for _ in range(12): m = np.cbrt(f * (M1 + m) ** 2)
    sel = keep & (K / (s * np.sqrt(2 / n_)) > 10); bd = sel & (m * MJ > 13) & (m * MJ < 80); return si[bd], M2[bd], bd.sum(), (sel & (m * MJ > 150)).sum(), v[bd]
import os; S0 = pd.read_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'transit_rate.csv')); q = R[R.source_id.isin(S0[S0.dwarf & (S0.n_sectors > 0) & (S0.period < 2)].source_id)].copy()
def expected(si, q, nd=200):                               # locked fraction if sin i (true) is drawn from si
    out = np.zeros(len(q)); f = 1.0361e-7 * q.K.values ** 3 * q.period.values; M1 = q.m1.values
    for _ in range(nd):
        s = rng.choice(si, len(q)); smin = q.simin.values; s = np.maximum(s, smin); m = np.cbrt(f * M1 ** 2) / s
        for _ in range(12): m = np.cbrt(f * (M1 + m) ** 2) / s
        a = 4.2083 * np.cbrt((M1 + m) * q.period.values ** 2); A = 1e6 * q.alpha.values * m / M1 * (q.r1.values / a) ** 3 * s ** 2; d = 4 * np.pi * rng.normal(0, q.sph.values)
        x, y = -A * np.cos(d) + rng.normal(0, q.n2.values), A * np.sin(d) + rng.normal(0, q.n2.values); out += (np.hypot(x, y) > 4 * q.n2.values) & (np.abs(np.degrees(np.arctan2(y, x)) % 360 - 180) < 45)
    return out / nd
from scipy.stats import beta
quick = '--full' not in sys.argv; print('\ncompanion law  rotation  BD-range orbits per 100 with m2sini>150 | sin i 16/50/84% | median true M2 | locked: expected if all orbits are real, observed, real fraction [95%]')
sub = {'all': q.sens > 0, 'sens>=30': q.sens >= 30, 'P<1': q.period < 1, 'P 1-2': q.period >= 1, 'sig0<10': q.sig0 < 10, 'sig0>=10': q.sig0 >= 10, 'sig0>=15': q.sig0 >= 15, 'n>20&e<.2&sig0>10': (q.n > 20) & (q.eccentricity < .2) & (q.sig0 > 10)}
for law, rot in ((('flat+desert', True), ('flat', True)) if quick else [(l, r) for l in ('flat', '1/M2', 'flat+desert') for r in (True, False)]):
    si, M2, nb, nh, v = sim(law, rot); e = expected(si, q); print(f'{law:12s} {str(rot):5s} {100*nb/nh:5.1f} | {np.percentile(si,16):.2f} {np.median(si):.2f} {np.percentile(si,84):.2f} | {np.median(M2):.2f}', flush=True)
    for l, k in sub.items():
        k = k.values; E, O, n = e[k].sum(), int(q.locked[k].sum()), k.sum(); eff = E / n; lo, hi = (beta.ppf(.025, O, n - O + 1) if O else 0) / eff, beta.ppf(.975, O + 1, n - O) / eff; print(f'      {l:18s} N {n:3d}: expected {E:5.1f}, observed {O:2d} -> real {O/E:.2f} [{lo:.2f}, {min(hi, 1):.2f}]')
print('every orbit at one inclination (raised to the lowest value allowed for a companion no heavier than the star):')
for s0 in (0.0, 0.1, 0.2, 0.3):
    e = expected(np.array([s0, s0]), q); out = []
    for l in ('all', 'sens>=30'):
        k = sub[l].values; E, O, n = e[k].sum(), int(q.locked[k].sum()), k.sum(); out.append(f'{l}: expected {E:.1f} of {n}, observed {O} -> real < {min(1, beta.ppf(.95, O + 1, n - O) * n / E):.2f} (95% one-sided)')
    print(f'  sin i = max({s0}, lowest): ' + ' | '.join(out))
print('median lowest sin i', q.simin.median().round(3), '| CPU s', round(__import__('time').process_time(), 1))
