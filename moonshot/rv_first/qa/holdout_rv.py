"""Hold-out test with Gaia's own velocities, independent of TESS.
The DR4 SB1 pipeline left out deblended / reblended transits of stars fainter than G_RVS = 12 (Damerdji et al. 2026, "Cleaning time series"). In the epoch tables these
are valid, unflagged velocities with bit 56 of radial_velocity_status set: dropping them reproduces rv_n_good_obs_primary. The published orbit never saw them, so they test it.
For each star: regress the held-out velocities on the published orbit (all elements fixed, free offset): slope beta = 1 for a correct orbit, 0 for a wrong one.
Only stars where the rule reproduces the catalogue number of epochs exactly are used. usage: holdout_rv.py sample.csv out.csv erv_dir [erv_dir2 ...]"""
import sys, glob, io, os, zipfile, numpy as np, pandas as pd
from scipy.stats import chi2 as X2
G = pd.read_csv(sys.argv[1]).drop_duplicates('source_id').set_index('source_id'); rows = []; seen = set(); miss = 0; JD0 = 2455197.5 - 2457936.875      # obs_time_rv from J2010.0, t_periastron from J2017.5
def orbit(t, g):
    e = g.eccentricity; M = 2 * np.pi * (t - g.t_periastron) / g.period; x = M + e * np.sin(M)
    for _ in range(50): x -= (x - e * np.sin(x) - M) / (1 - e * np.cos(x))
    w = np.radians(g.arg_periastron); return g.K * (np.cos(2 * np.arctan2(np.sqrt(1 + e) * np.sin(x / 2), np.sqrt(1 - e) * np.cos(x / 2)) + w) + e * np.cos(w))
def slope(m, v, s):
    w = 1 / s ** 2; dm, dv = m - (w * m).sum() / w.sum(), v - (w * v).sum() / w.sum(); S = (w * dm ** 2).sum(); b = (w * dm * dv).sum() / S; return b, S ** -.5, (w * (dv - b * dm) ** 2).sum(), (w * dv ** 2).sum(), (w * (dv - dm) ** 2).sum()
for D in sys.argv[3:]:
    for z in sorted(glob.glob(D + '/*.zip')):
        Z = zipfile.ZipFile(z)
        for m in Z.namelist():
            d = pd.read_csv(io.BytesIO(Z.read(m)), dtype={'radial_velocity_status': 'int64'})
            if not len(d) or d.source_id.iloc[0] not in G.index or d.source_id.iloc[0] in seen: continue
            s = d.source_id.iloc[0]; seen.add(s); g = G.loc[s]; d = d[(d.rv_validity_flag.astype(str).str.lower() == 'true') & (d.outlier_status == 0) & (d.radial_velocity_error > 0) & d.radial_velocity.notna()]
            b56 = ((d.radial_velocity_status.values >> 56) & 1).astype(bool); u, h = d[~b56], d[b56]
            if len(u) != g.n: miss += 1; continue
            r = dict(source_id=s, m2sini=g.m2sini, period=g.period, e=g.eccentricity, K=g.K, sig0=g.sig0, n_used=len(u), n_held=len(h)); T = lambda q: q.obs_time_rv.values + JD0
            r['beta_used'], r['s_used'], a, _, c = slope(orbit(T(u), g), u.radial_velocity.values, u.radial_velocity_error.values); r['chi2r_used'] = c / (g.n - 6); r['chi2r_cat'] = g.chi2r
            if len(h) >= 4: r['beta'], r['s'], a, c0, c1 = slope(orbit(T(h), g), h.radial_velocity.values, h.radial_velocity_error.values); r.update(chi2_const=c0, chi2_orbit=c1, dof=len(h) - 1, scale=max(1, np.sqrt(a / (len(h) - 2))))
            rows.append(r)
R = pd.DataFrame(rows); R.to_csv(sys.argv[2], index=False, float_format='%.5g'); print(f'stars read {len(seen)}, epoch count reproduced {len(R)}, not reproduced {miss}')
for l, q in (('13-80 M_J', R[R.m2sini < 80]), ('> 150 M_J control', R[R.m2sini > 150])):
    if not len(q): continue
    x = q[q.beta.notna()].copy(); x['S'] = x.s * x.scale; w = 1 / (x.S ** 2 + .04); b = (w * x.beta).sum() / w.sum(); rng = np.random.default_rng(1); B = [(lambda k: (w.values[k] * x.beta.values[k]).sum() / w.values[k].sum())(rng.integers(0, len(x), len(x))) for _ in range(2000)] if len(x) else [np.nan]
    print(f'{l}: fitted epochs N {len(q)}: slope median {q.beta_used.median():.2f}, chi2_red from epochs {q.chi2r_used.median():.2f} vs from gof {q.chi2r_cat.median():.2f}')
    print(f'   held-out epochs (>= 4): {len(x)} stars, {int(x.n_held.sum())} velocities | mean slope {b:.2f} [{np.percentile(B, 2.5):.2f}, {np.percentile(B, 97.5):.2f}] | real only (0 excluded at 3 sigma, 1 not): {((x.beta / x.S > 3) & (abs(x.beta - 1) / x.S < 3)).sum()} | false only (1 excluded, 0 not): {(((1 - x.beta) / x.S > 3) & (abs(x.beta) / x.S < 3)).sum()} | neither excluded {((abs(x.beta) / x.S < 3) & (abs(x.beta - 1) / x.S < 3)).sum()} | constant fits the held-out velocities better than the orbit in {(x.chi2_const < x.chi2_orbit).sum()}')
    print(f'   held-out chi2/dof: constant {(x.chi2_const.sum() / x.dof.sum()):.2f}, published orbit {(x.chi2_orbit.sum() / x.dof.sum()):.2f}')
# real fraction = mean slope of the targets / mean slope of the certain binaries (the control calibrates poor deblended velocities); joint bootstrap over stars
x = R[R.beta.notna()].copy(); x['S'] = x.s * x.scale; x['w'] = 1 / (x.S ** 2 + .04); A, B = x[x.m2sini < 80], x[x.m2sini > 150]; rng = np.random.default_rng(3)
if len(B):
    for l, f in (('weighted mean', lambda q: np.average(q.beta, weights=q.w)), ('unweighted mean', lambda q: q.beta.mean()), ('median', lambda q: q.beta.median()), ('share with slope 0.5-1.5', lambda q: q.beta.between(.5, 1.5).mean())):
        b = np.array([(f(A.iloc[rng.integers(0, len(A), len(A))]), f(B.iloc[rng.integers(0, len(B), len(B))])) for _ in range(3000)]); r = b[:, 0] / b[:, 1]
        print(f'{l:26s} targets {f(A):5.2f} [{np.percentile(b[:, 0], 2.5):.2f}, {np.percentile(b[:, 0], 97.5):.2f}] | certain binaries {f(B):5.2f} [{np.percentile(b[:, 1], 2.5):.2f}, {np.percentile(b[:, 1], 97.5):.2f}] | ratio {f(A) / f(B):5.2f}, 95% upper limit {np.percentile(r, 95):.2f}')
    # what slopes in 0.5-1.5 would chance give for wrong orbits?  shuffle: use each star's error with a true slope of 0
    print('share with slope 0.5-1.5 expected for wrong orbits from the errors alone:', round(float(np.mean([(np.abs(rng.normal(0, A.S.values) - 1) < .5).mean() for _ in range(2000)])), 2), '| targets observed', round(A.beta.between(.5, 1.5).mean(), 2))
    print('certain binaries with slope < 0.5:', int((B.beta < .5).sum()), 'of', len(B), '| wrongly flagged false-only:', int((((1 - B.beta) / B.S > 3) & (abs(B.beta) / B.S < 3)).sum()))
