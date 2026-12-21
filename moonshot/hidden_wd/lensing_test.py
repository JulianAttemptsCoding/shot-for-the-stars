"""Self-lensing search for a dark compact companion: short-window detrending (spots), then a box at the
companion-in-front conjunction from the Gaia epoch-RV ephemeris, scanned over +-2 sigma of the propagated timing,
compared with the same max-statistic at random phases. usage: lensing_test.py tess.npy T_front P eT eP covTP dur_d [drop]"""
import sys, numpy as np
from wotan import flatten
t, f, sec = np.load(sys.argv[1]); T, P, eT, eP, cTP, dur = map(float, sys.argv[2:8])
drop = [int(x) for x in sys.argv[8].split(',')] if len(sys.argv) > 8 else []
keep = ~np.isin(sec, drop) & np.isfinite(f); t, f, sec = t[keep], f[keep], sec[keep]
F = np.full_like(f, np.nan)
for s in np.unique(sec):
    m = sec == s; F[m] = flatten(t[m], f[m] / np.nanmedian(f[m]), method='biweight', window_length=float(__import__('os').environ.get('WIN', 0.5)), break_tolerance=0.3)
ok = np.isfinite(F); t, F, sec = t[ok], F[ok], sec[ok]
F = np.where(np.abs(F - 1) > 5 * 1.4826 * np.median(np.abs(F - 1)), np.nan, F); ok = np.isfinite(F); t, F, sec = t[ok], F[ok], sec[ok]
n = np.round((np.median(t) - T) / P); sig_ph = np.sqrt(eT**2 + (n * eP)**2 + 2 * n * cTP * eT * eP) / P   # timing error (phase) at data epoch
def box(ph0):
    x = (((t - T) / P - ph0 + 0.5) % 1 - 0.5) * P; i = np.abs(x) < dur / 2; o = (np.abs(x) > dur) & (np.abs(x) < 3 * dur)
    return 1e6 * (np.mean(F[i]) - np.median(F[o])) if i.sum() > 5 else np.nan        # positive = brightening
grid = np.linspace(-2 * sig_ph, 2 * sig_ph, 9)
stat = lambda c: np.nanmax([box(c + d) for d in grid])
obs, at0 = stat(0.0), box(0.0); occ = box(0.5)
rng = np.random.default_rng(3); cen = rng.uniform(0.1, 0.9, 400); cen = cen[np.abs(cen - 0.5) > 0.1][:250]
null = np.array([stat(c) for c in cen]); nul0 = np.array([box(c) for c in cen])
print(f'sectors {sorted(set(sec.astype(int)))}, {len(t)} pts; timing sigma at data epoch {sig_ph*P*24:.2f} h; box {dur*24:.2f} h')
print(f'box at predicted conjunction: {at0:+.0f} ppm  (null sd {np.std(nul0):.0f}, z {(at0-np.mean(nul0))/np.std(nul0):+.1f})')
print(f'max over +-2 sigma timing: {obs:+.0f} ppm; fraction of random phases with larger max: {np.mean(null >= obs):.3f}')
print(f'phase 0.5 (companion behind; occultation): {occ:+.0f} ppm (positive = brighter)')
