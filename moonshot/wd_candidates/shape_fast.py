"""Trapezoid fit to the fast-cadence (<= 200 s) part of a saved light curve (t, flux) at phase 0 and a box
measurement at phase 0.5 with an empirical error (same-width boxes at 300 random phases).
Usage: python shape_fast.py lc.npy P T0 dur_h t_min"""
import sys, numpy as np
from scipy.optimize import least_squares
d = np.load(sys.argv[1]); P, T0, dur, tmin = float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]) / 24, float(sys.argv[5])
t, f = d[d[:, 0] > tmin].T
x = (((t - T0) / P + 0.5) % 1 - 0.5) * P
def trap(p, x):
    dd, T14, tau, x0 = p; tau = np.clip(tau, 1e-4, T14 / 2); y = np.zeros_like(x); a = np.abs(x - x0)
    y[a <= T14 / 2 - tau] = dd; s = (a > T14 / 2 - tau) & (a < T14 / 2); y[s] = dd * (T14 / 2 - a[s]) / tau; return 1 - y
w = np.abs(x) < 2.5 * dur
fits = []
for tau0 in (0.01, 0.05, 0.15, 0.3):
    r = least_squares(lambda p: trap(p, x[w]) - f[w], [3.8e-3, dur, tau0 * dur, 0], bounds=([0, 0.3 * dur, 1e-4, -0.1], [0.1, 3 * dur, 1.5 * dur, 0.1]))
    fits.append((r.cost, r.x))
cost, (dd, T14, tau, x0) = min(fits, key=lambda z: z[0])
# profile the ingress time: chi2 vs tau with the other parameters refit
sig = np.std(f[np.abs(x) > 1.5 * dur]); prof = []
for tf in np.array([0.5, 2, 5, 10, 20, 30, 45, 60, 80]) / 1440:
    r = least_squares(lambda p: trap([p[0], p[1], tf, p[2]], x[w]) - f[w], [dd, T14, x0], bounds=([0, 0.3 * dur, -0.1], [0.1, 3 * dur, 0.1]))
    prof.append((tf * 1440, 2 * r.cost / sig ** 2))
c0 = min(c for _, c in prof)
print(f'points {len(t)} (fast cadence), in-eclipse {int((np.abs(x - x0) < T14 / 2).sum())}; depth {1e6*dd:.0f} ppm, T14 {24*T14:.2f} h, ingress {1440*tau:.1f} min')
print('ingress profile (min: delta chi2):', ', '.join(f'{a:.0f}:{c - c0:.1f}' for a, c in prof))
x5 = (((t - T0) / P) % 1 - 0.5) * P
def box(xx):
    i = np.abs(xx) < 0.45 * T14; o = (np.abs(xx) > 0.75 * T14) & (np.abs(xx) < 2.5 * T14)
    return (np.median(f[o]) - np.mean(f[i])) if i.sum() > 20 else np.nan
rng = np.random.default_rng(0)
null = np.array([box((((t - T0) / P - c + 0.5) % 1 - 0.5) * P) for c in rng.uniform(0.08, 0.42, 300) * rng.choice([-1, 1], 300) + 0.0])
null = null[np.isfinite(null)]
print(f'phase 0.5 box: {1e6*box(x5):+.0f} ppm (positive = dip); empirical sigma {1e6*1.4826*np.median(np.abs(null - np.median(null))):.0f} ppm from {len(null)} random phases')
