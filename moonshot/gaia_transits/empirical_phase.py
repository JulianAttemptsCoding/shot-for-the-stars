"""Empirical significance of box depths: compare phase 0 and phase 0.5 with box depths at 400 random phases (same P, dur),
using the cutout photometry of the listed sectors. usage: empirical_phase.py SID P T0 DUR sectors(comma) [dir]"""
import sys, numpy as np
from wotan import flatten
sid, P, T0, dur = sys.argv[1], *map(float, sys.argv[2:5]); secs = [int(s) for s in sys.argv[5].split(',')]
z = np.load(f"{sys.argv[6] if len(sys.argv) > 6 else 'lc_cut'}/{sid}.npz", allow_pickle=True)
T, F = [], []
for s in secs:
    m = z['sector'] == s; t, f = z['time'][m], z['flux'][m] / np.nanmedian(z['flux'][m])
    T.append(t); F.append(flatten(t, f, method='biweight', window_length=max(3 * dur, 0.75), break_tolerance=0.5))
t, f = np.concatenate(T), np.concatenate(F); ok = np.isfinite(f); t, f = t[ok], f[ok]
def box(ph0):
    x = (((t - T0) / P - ph0 + 0.5) % 1 - 0.5) * P; i = np.abs(x) < 0.35 * dur; o = (np.abs(x) > 0.75 * dur) & (np.abs(x) < 3 * dur)
    return 1e3 * (np.median(f[o]) - np.mean(f[i])) if i.sum() > 3 else np.nan
d0, d5 = box(0.0), box(0.5)
rng = np.random.default_rng(0); ph = rng.uniform(0.08, 0.92, 600); ph = ph[np.abs(ph - 0.5) > 0.08][:400]
null = np.array([box(p) for p in ph]); null = null[np.isfinite(null)]; s = 1.4826 * np.median(np.abs(null - np.median(null)))
print(f'sectors {secs}: phase-0 depth {d0:.2f} ppt ({(d0-np.median(null))/s:.1f} sigma_emp), phase-0.5 {d5:.2f} ppt ({(d5-np.median(null))/s:.1f} sigma_emp); '
      f'null median {np.median(null):.2f}, robust sigma {s:.2f}, fraction of null >= phase-0.5: {np.mean(null >= d5):.3f}')
