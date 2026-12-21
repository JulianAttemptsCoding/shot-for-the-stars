"""Two-step version: (1) per-sector trend + harmonics k=1..3 fitted with both conjunction windows masked; (2) trapezoid
fit and ingress profile on the residual fold. usage: ingress_masked.py lc.npy T0 P sectors:exptime,... [mask_h]"""
import sys, numpy as np
from scipy.optimize import least_squares
t, f, sec, exp = np.load(sys.argv[1]); T0, P = float(sys.argv[2]), float(sys.argv[3]); mh = float(sys.argv[5]) / 24 if len(sys.argv) > 5 else 2.5 / 24
use = [tuple(map(int, x.split(':'))) for x in sys.argv[4].split(',')]
m = np.zeros_like(t, bool)
for s, e in use: m |= (sec == s) & (exp == e)
t, f, sec, exp = t[m], f[m], sec[m], exp[m]; t = t + 2457000.0 if t.max() < 2.4e6 else t
x = (((t - T0) / P + 0.5) % 1 - 0.5) * P; x5 = (((t - T0) / P) % 1 - 0.5) * P
oot = (np.abs(x) > mh) & (np.abs(x5) > mh); R = np.full_like(f, np.nan); amps = []
for s in sorted(set(sec)):
    j = sec == s; w = 2 * np.pi * (t[j] - T0) / P; tt = (t[j] - t[j].mean()) / 10
    X = np.vstack([np.ones(j.sum()), tt, tt**2] + [g(k * w) for k in (1, 2, 3) for g in (np.cos, np.sin)]).T
    k_ = oot[j]; b = np.linalg.lstsq(X[k_], f[j][k_], rcond=None)[0]
    for _ in range(2):
        rr = f[j][k_] - X[k_] @ b; good = np.abs(rr) < 4 * np.std(rr); b = np.linalg.lstsq(X[k_][good], f[j][k_][good], rcond=None)[0]
    R[j] = f[j] / (X @ b); amps.append((int(s), *np.round(b[3:9] / b[0] * 1e6).astype(int)))
print('harmonics per sector (ppm) [sector, cos1, sin1, cos2, sin2, cos3, sin3]:'); [print('  ', a) for a in amps]
sig = np.array([np.std(np.diff(R[sec == s])) / np.sqrt(2) for s in sec])
sub = np.linspace(-0.5, 0.5, 7)
def trap(xx, d, T14, tau): return d * np.clip((T14 / 2 - np.abs(xx)) / max(tau, 1e-4), 0, 1)
def model(p, tau=None):
    d, T14, ta, dt = p; ta = ta if tau is None else tau
    return 1 - np.mean([trap(x - dt + s_ * exp / 86400, d, T14, ta) for s_ in sub], axis=0)
win = np.abs(x) < 0.4 * P
lo, hi = [0, 0.5 / 24, 1 / 1440, -0.03], [0.02, 5 / 24, 2.5 / 24, 0.03]
best = min((least_squares(lambda p: ((R - model(p)) / sig)[win], [1.7e-3, T, 10 / 1440, 0], bounds=(lo, hi)) for T in (1.5 / 24, 2 / 24, 3 / 24, 4 / 24)), key=lambda r: r.cost)
chi0 = 2 * best.cost; n = win.sum(); beta = np.sqrt(chi0 / (n - 4)); C = np.linalg.pinv(best.jac.T @ best.jac) * beta**2; e = np.sqrt(np.diag(C))
d, T14, ta, dt = best.x
in5 = np.abs(x5) < T14 / 2; o5 = (np.abs(x5) > T14) & (np.abs(x5) < 3 * T14)
d5 = np.median(R[o5]) - np.mean(R[in5]); e5 = np.std(R[o5]) / np.sqrt(in5.sum()) * beta
print(f'N {n} in fit window, chi2/dof {chi0/(n-4):.3f}')
print(f'dip: depth {d*1e6:.0f} ± {e[0]*1e6:.0f} ppm, T14 {T14*24:.2f} ± {e[1]*24:.2f} h, ingress {ta*1440:.1f} ± {e[2]*1440:.1f} min, mid offset {dt*1440:+.1f} ± {e[3]*1440:.1f} min')
print(f'phase 0.5 (same T14): {d5*1e6:+.0f} ± {e5*1e6:.0f} ppm (positive = dip)')
for tf in [2, 5, 10, 20, 30, 45, 60]:
    rr = min((least_squares(lambda p: ((R - model(np.r_[p[:2], 0, p[2]], tf / 1440)) / sig)[win], [best.x[0], T, best.x[3]], bounds=([0, 0.5 / 24, -0.03], [0.02, 5 / 24, 0.03])) for T in (best.x[1], 1.5 / 24, 2.5 / 24)), key=lambda r: r.cost)
    print(f'  ingress fixed {tf:2d} min: delta chi2 {(2 * rr.cost - chi0) / beta**2:6.1f}   (depth {rr.x[0]*1e6:.0f} ppm, T14 {rr.x[1]*24:.2f} h)')
