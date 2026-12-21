"""Ingress-duration test for a single dip on a star with orbital (ellipsoidal/beaming/reflection) modulation:
per-sector linear trend + harmonics of the orbital period (k = 1, 2) fitted together with a trapezoid at phase 0
(depth, T14, ingress tau, mid-time offset) and a box at phase 0.5, with exposure-time supersampling.
Profiles chi2 over a grid of fixed tau. usage: ingress_harmonic.py lc.npy T0 P sectors:exptime,... """
import sys, numpy as np
from scipy.optimize import least_squares
t, f, sec, exp = np.load(sys.argv[1]); T0, P = float(sys.argv[2]), float(sys.argv[3])
use = [tuple(map(int, x.split(':'))) for x in sys.argv[4].split(',')]
m = np.zeros_like(t, bool)
for s, e in use: m |= (sec == s) & (exp == e)
t, f, sec, exp = t[m], f[m], sec[m], exp[m]
if t.max() < 2.4e6: t = t + 2457000.0
secs = sorted(set(sec.astype(int))); ns = len(secs); si = np.array([secs.index(int(s)) for s in sec])
sub = np.linspace(-0.5, 0.5, 7)
def trap(x, d, T14, tau):                 # x in days from mid-dip; returns fractional dimming
    a = np.abs(x); return d * np.clip((T14 / 2 - a) / max(tau, 1e-4), 0, 1)
def model(p, tau_fixed=None):
    d, T14, tau, dt, d2 = p[:5]; tau = tau if tau_fixed is None else tau_fixed
    ph = ((t - T0 - dt) / P) % 1; x = ((ph + 0.5) % 1 - 0.5) * P; x5 = ((ph % 1) - 0.5) * P
    dim = np.mean([trap(x + s * exp / 86400, d, T14, tau) for s in sub], axis=0)
    box = d2 * (np.abs(x5) < T14 / 2)
    out = np.empty_like(t); q = p[5:].reshape(ns, 6)
    for k in range(ns):
        j = si == k; tt = t[j] - t[j].mean(); w = 2 * np.pi * ((t[j] - T0) / P)
        out[j] = q[k, 0] + q[k, 1] * tt + q[k, 2] * np.cos(w) + q[k, 3] * np.sin(w) + q[k, 4] * np.cos(2 * w) + q[k, 5] * np.sin(2 * w)
    return out * (1 - dim - box)
sig = np.array([np.std(np.diff(f[si == k])) / np.sqrt(2) for k in range(ns)])[si]
p0 = np.r_[1.7e-3, 2.0 / 24, 10 / 1440, 0.0, 0.0, np.tile([1, 0, 0, 0, 0, 0], ns)]
lo = np.r_[0, 0.5 / 24, 1 / 1440, -0.05, -0.01, np.tile([-np.inf] * 6, ns)]; hi = np.r_[0.02, 6 / 24, 3 / 24, 0.05, 0.01, np.tile([np.inf] * 6, ns)]
r = least_squares(lambda p: (f - model(p)) / sig, p0, bounds=(lo, hi), x_scale='jac')
res = (f - model(r.x)) / sig; clip = np.abs(res) < 5; t, f, sec, exp, si, sig = t[clip], f[clip], sec[clip], exp[clip], si[clip], sig[clip]
r = least_squares(lambda p: (f - model(p)) / sig, r.x, bounds=(lo, hi), x_scale='jac')
chi_best = 2 * r.cost; dof = len(f) - len(r.x); beta = np.sqrt(chi_best / dof)
J = r.jac; C = np.linalg.pinv(J.T @ J) * beta ** 2; e = np.sqrt(np.diag(C))
d, T14, tau, dt, d2 = r.x[:5]
print(f'sectors {secs}, N {len(f)}, chi2/dof {chi_best/dof:.3f}')
print(f'depth {d*1e6:.0f} ± {e[0]*1e6:.0f} ppm, T14 {T14*24:.2f} ± {e[1]*24:.2f} h, ingress {tau*1440:.1f} ± {e[2]*1440:.1f} min, mid offset {dt*1440:.1f} ± {e[3]*1440:.1f} min, phase-0.5 box {d2*1e6:+.0f} ± {e[4]*1e6:.0f} ppm (positive = dip)')
q = r.x[5:].reshape(ns, 6); print('harmonic amplitudes per sector (ppm): cos1/sin1/cos2/sin2 =', [tuple(np.round(x[2:] * 1e6).astype(int)) for x in q])
for tf in [2, 5, 10, 20, 30, 45, 60, 80]:
    pf = r.x.copy(); lo2, hi2 = lo.copy(), hi.copy()
    rr = least_squares(lambda p: (f - model(p, tf / 1440)) / sig, pf, bounds=(lo2, hi2), x_scale='jac')
    print(f'  tau fixed {tf:3d} min: delta chi2 = {(2 * rr.cost - chi_best) / beta**2:7.1f}  (T14 {rr.x[1]*24:.2f} h, depth {rr.x[0]*1e6:.0f} ppm)')
