import sys, numpy as np, pandas as pd
from scipy.optimize import least_squares
fn, P, T0, eP, eT0 = sys.argv[1], *map(float, sys.argv[2:6])
e = pd.read_csv(fn)
ok = (e.rv_validity_flag.astype(str).str.lower() == 'true') & np.isfinite(e.radial_velocity) & (e.radial_velocity_error > 0) & (e.rv_outlier_condition.fillna(0) == 0)
print('epochs', len(e), 'valid', ok.sum())
g = e[ok]; t = g.obs_time_rv.values + 2455197.5; v = g.radial_velocity.values; s = g.radial_velocity_error.values
N = np.median(t - T0) / P; print('cycles', round(N), 'ephemeris phase err %.4f' % (np.hypot(eT0, N * eP) / P))
ph = 2 * np.pi * (t - T0) / P
A = np.vstack([np.ones_like(t), np.sin(ph), np.cos(ph)]).T; W = 1 / s ** 2
cov = np.linalg.inv(A.T @ (A * W[:, None])); c = cov @ (A.T @ (W * v)); chi2 = np.sum(W * (v - A @ c) ** 2); dof = len(t) - 3
cov *= max(1, chi2 / dof)
print('gamma %.1f  K_lock %.1f ± %.1f (%.1f sig)  quad %.1f ± %.1f (%.1f sig)  chi2_red %.2f' % (c[0], -c[1], np.sqrt(cov[1,1]), -c[1]/np.sqrt(cov[1,1]), c[2], np.sqrt(cov[2,2]), c[2]/np.sqrt(cov[2,2]), chi2/dof))
def res(p): return (v - (p[0] - p[1] * np.sin(2*np.pi*(t - T0)/P - p[2]))) / s
best = min((least_squares(res, [c[0], 30, p0]) for p0 in np.linspace(-3, 3, 7)), key=lambda r: r.cost)
g0, K, phi = best.x
if K < 0: K, phi = -K, phi + np.pi
dphi = (phi / (2*np.pi) + 0.5) % 1 - 0.5
J = best.jac; cv = np.linalg.inv(J.T @ J) * max(1, 2*best.cost/(len(t)-3))
print('free-phase K %.1f ± %.1f, phase offset from transit-predicted %.3f ± %.3f cycles' % (K, np.sqrt(cv[1,1]), dphi, np.sqrt(cv[2,2])/(2*np.pi)))
rng = np.random.default_rng(0); ks = []
for _ in range(5000):
    phr = 2*np.pi*((t - T0)/P + rng.random()); Ar = np.vstack([np.ones_like(t), np.sin(phr), np.cos(phr)]).T
    ks.append(-np.linalg.lstsq(Ar*np.sqrt(W)[:,None], v*np.sqrt(W), rcond=None)[0][1])
print('random-phase control: fraction with K_lock >= observed %.4f' % np.mean(np.array(ks) >= -c[1]))
np.savetxt(fn.replace('.csv', '_phase.txt'), np.c_[((t - T0) / P) % 1, v, s], fmt='%.5f')
