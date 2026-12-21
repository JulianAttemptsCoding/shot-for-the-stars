"""Box flux vs phase offset from the predicted companion-in-front conjunction, per sector (same detrending as lensing_test.py)."""
import sys, numpy as np
from wotan import flatten
t, f, sec = np.load(sys.argv[1]); T, P, dur = 2457939.22858, 2.7512766, 0.066
keep = ~np.isin(sec, [65]) & np.isfinite(f); t, f, sec = t[keep], f[keep], sec[keep]
offs = np.arange(-0.15, 0.151, 0.025)
print('offset(h):', ' '.join(f'{o*P*24:6.1f}' for o in offs))
for s in list(np.unique(sec)) + ['all']:
    m = np.ones_like(t, bool) if s == 'all' else sec == s
    tt = t[m]; F = np.concatenate([flatten(t[(sec == q) & m], f[(sec == q) & m] / np.nanmedian(f[(sec == q) & m]), method='biweight', window_length=0.5, break_tolerance=0.3) for q in np.unique(sec[m])])
    tt = np.concatenate([t[(sec == q) & m] for q in np.unique(sec[m])]); ok = np.isfinite(F); tt, F = tt[ok], F[ok]
    row = []
    for o in offs:
        x = (((tt - T) / P - o + 0.5) % 1 - 0.5) * P; i = np.abs(x) < dur / 2; out = (np.abs(x) > dur) & (np.abs(x) < 3 * dur)
        row.append(1e6 * (np.mean(F[i]) - np.median(F[out])) if i.sum() > 5 else np.nan)
    rms = 1e6 * np.std(F); print(f'S{s}: ' if s != 'all' else 'all: ', ' '.join(f'{v:+6.0f}' for v in row), f'  (pt rms {rms:.0f})')
