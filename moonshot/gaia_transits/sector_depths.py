"""Per-sector box depth at a fixed ephemeris for one target, QLP (lc/) vs own FFI cutouts (lc_cut/).
usage: sector_depths.py SID P T0_BTJD DUR_D"""
import sys, numpy as np
from wotan import flatten
sid, P, T0, dur = sys.argv[1], *map(float, sys.argv[2:5])
def depths(path, P, T0):
    z = np.load(path, allow_pickle=True); out = {}
    for s in np.unique(z['sector']):
        m = z['sector'] == s; t, f = z['time'][m], z['flux'][m]; ok = np.isfinite(f); t, f = t[ok], f[ok] / np.nanmedian(f[ok])
        ff = flatten(t, f, method='biweight', window_length=max(3 * dur, 0.75), break_tolerance=0.5)
        x = (((t - T0) / P + 0.5) % 1 - 0.5) * P; i = np.abs(x) < 0.35 * dur; o = (np.abs(x) > 0.75 * dur) & (np.abs(x) < 3 * dur)
        x5 = (((t - T0) / P) % 1 - 0.5) * P; i5 = np.abs(x5) < 0.35 * dur
        ok2 = np.isfinite(ff)
        if (i & ok2).sum() < 3: continue
        rms = np.nanstd(ff[ok2 & (np.abs(x) > 1.5 * dur)]); n = (i & ok2).sum()
        d = np.nanmedian(ff[o & ok2]) - np.nanmean(ff[i & ok2]); d5 = np.nanmedian(ff[o & ok2]) - np.nanmean(ff[i5 & ok2]) if (i5 & ok2).sum() > 2 else np.nan
        out[int(s)] = (1e3 * d, 1e3 * rms / np.sqrt(n), n, 1e3 * d5, len(np.unique(np.round((t[i & ok2] - T0) / P))))
    return out
best = None
for Pt in np.linspace(P - 0.0006, P + 0.0006, 61):          # refine P on the merged set (5 years of baseline)
    dd = depths(f'lc_merged/{sid}.npz', Pt, T0); snr = sum(v[0] / v[1] for v in dd.values())
    if best is None or snr > best[0]: best = (snr, Pt)
P = best[1]; print(f'refined P {P:.6f} d (input {sys.argv[2]})')
for lab, d in [('QLP', 'lc'), ('cutout', 'lc_cut')]:
    for s, (dep, err, n, d5, nev) in sorted(depths(f'{d}/{sid}.npz', P, T0).items()):
        print(f'{lab:7s} S{s:<3d} depth {dep:6.2f} ± {err:4.2f} ppt  ({n} pts, {nev} events)   phase-0.5 {d5:6.2f} ppt')
