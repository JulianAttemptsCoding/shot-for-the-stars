"""TESS photometry of an antiphase TOI: fold on (P, T0), fit a trapezoid (depth, total duration T14, ingress
tau) at phase 0, and measure the mean flux in a T14-wide box at phase 0.5 (WD transit + self-lensing).
Usage: python tess_shape.py TIC P T0_BJD dur_hours [out.npy]"""
import sys, numpy as np, lightkurve as lk, warnings; warnings.filterwarnings('ignore')
from wotan import flatten
from scipy.optimize import least_squares
tic, P, T0, dur = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]) / 24
sr = lk.search_lightcurve(f'TIC {tic}', mission='TESS')
tab = sr.table; best = {}
rank = {'SPOC': 0, 'TESS-SPOC': 1, 'QLP': 2}
for i, r in enumerate(tab):
    a = str(r['author']); s = int(r['sequence_number']) if 'sequence_number' in tab.colnames else i
    if a in rank and (s not in best or (rank[a], float(r['exptime'])) < best[s][0]): best[s] = ((rank[a], float(r['exptime'])), i)
t, f, src = [], [], []
for s, (_, i) in sorted(best.items()):
    lc = sr[i].download(quality_bitmask='default')
    col = 'pdcsap_flux' if 'pdcsap_flux' in lc.columns else ('kspsap_flux' if 'kspsap_flux' in lc.columns else 'sap_flux')
    lc = lk.LightCurve(time=lc.time, flux=lc[col]).remove_nans().normalize()
    fv = lc.flux.value; fv = np.asarray(fv.filled(np.nan) if hasattr(fv, 'filled') else fv, dtype=float)
    t.append(np.asarray(lc.time.value, dtype=float) + 2457000); f.append(fv); src.append(f'S{s}:{sr[i].author[0]}:{int(float(sr[i].exptime[0].value))}s')
t = np.concatenate(t); f = np.concatenate(f); g_ = np.isfinite(f) & np.isfinite(t); t, f = t[g_], f[g_]; print('sectors', ' '.join(src), '| points', len(t))
ph = ((t - T0) / P + 0.5) % 1 - 0.5
intr = (np.abs(ph * P) < 0.75 * dur) | (np.abs((((t - T0) / P) % 1 - 0.5) * P) < 0.75 * dur)
ff = flatten(t, f, method='biweight', window_length=max(3 * dur, 0.75), break_tolerance=0.5)
# re-detrend with eclipses masked: fit the trend on out-of-event points only
from wotan import flatten as fl2
trend = fl2(t, np.where(intr, np.nan, f), method='biweight', window_length=max(3 * dur, 0.75), return_trend=True, break_tolerance=0.5)[1]
gd = np.isfinite(trend); trend = np.interp(t, t[gd], trend[gd])  # bridge the masked eclipses
ff = f / trend; m = np.isfinite(ff); t, ff, ph = t[m], ff[m], ph[m]
# refine (P, T0) on a grid by maximizing the box depth at phase 0 (catalogue ephemerides drift over years)
def boxdepth(Pt, Tt):
    xx = (((t - Tt) / Pt + 0.5) % 1 - 0.5) * Pt; i_ = np.abs(xx) < 0.35 * dur; o_ = (np.abs(xx) > 0.75 * dur) & (np.abs(xx) < 2.5 * dur)
    return np.median(ff[o_]) - np.mean(ff[i_]) if i_.sum() > 10 else -1
Ps = P * (1 + np.linspace(-3e-4, 3e-4, 61)); Ts = T0 + np.linspace(-0.3, 0.3, 61) * dur
D = np.array([[boxdepth(a, b) for b in Ts] for a in Ps]); i, j = np.unravel_index(np.argmax(D), D.shape)
print(f'refined P {Ps[i]:.6f} (cat {P:.6f}), T0 {Ts[j]:.5f} (cat {T0:.5f}); box depth {1e6*D[i,j]:.0f} ppm vs {1e6*boxdepth(P, T0):.0f} at catalogue')
P, T0 = Ps[i], Ts[j]; ph = ((t - T0) / P + 0.5) % 1 - 0.5
def trap(p, x):
    d, T14, tau, x0 = p; tau = np.clip(tau, 1e-4, T14 / 2); y = np.zeros_like(x); a = np.abs(x - x0)
    y[a <= T14 / 2 - tau] = d; s = (a > T14 / 2 - tau) & (a < T14 / 2); y[s] = d * (T14 / 2 - a[s]) / tau; return 1 - y
x = ph * P; w = np.abs(x) < 2.5 * dur
r = least_squares(lambda p: trap(p, x[w]) - ff[w], [3e-3, dur, dur / 10, 0], bounds=([0, 0.3 * dur, 1e-4, -0.1], [0.1, 3 * dur, 1.5 * dur, 0.1]))
J = r.jac; cov = np.linalg.pinv(J.T @ J) * np.sum(r.fun ** 2) / (w.sum() - 4); e = np.sqrt(np.diag(cov))
d, T14, tau, x0 = r.x
print(f'phase 0: depth {1e6*d:.0f} ± {1e6*e[0]:.0f} ppm, T14 {24*T14:.2f} ± {24*e[1]:.2f} h, ingress {24*60*tau:.1f} ± {24*60*e[2]:.1f} min, tau/T14 {tau/T14:.3f}, mid offset {24*60*x0:.1f} min')
rms = np.std(ff[np.abs(ph * P) > 1.5 * dur]); x5 = (((t - T0) / P) % 1 - 0.5) * P
inn = np.abs(x5) < T14 / 2 * 0.9; out = (np.abs(x5) > 0.75 * T14) & (np.abs(x5) < 2.5 * T14)
n_ev = len(np.unique(np.round((t[inn] - T0) / P - 0.5)))
d5 = np.median(ff[out]) - np.mean(ff[inn]); e5 = rms / np.sqrt(inn.sum()) * 1.3
print(f'phase 0.5: dip {1e6*d5:+.0f} ± {1e6*e5:.0f} ppm (positive = dip; {inn.sum()} points, {n_ev} events; white-noise error x1.3)')
if len(sys.argv) > 5: np.save(sys.argv[5], np.c_[t, ff])
