"""TESS photometry of a Gaia DR4 SB1 dark-companion candidate. Phase 0 = companion in front of the star (f + omega_star = 90 deg,
RV decreasing through gamma). Fits per-sector cubic + harmonics: reflection (cos 2pi phi), beaming (sin 2pi phi),
ellipsoidal (cos 4pi phi), then looks for a self-lensing flare at phase 0 and an eclipse at phase 0.5 (box, duration from geometry).
Usage: tess_check.py SOURCE_ID RA DEC P TPERI_J2017.5 OMEGA_DEG ECC DUR_H"""
import sys, warnings, numpy as np, lightkurve as lk
warnings.filterwarnings('ignore')
sid, ra, dec, P, tp, om, e, dur = sys.argv[1], *map(float, sys.argv[2:9])
f = np.radians(90 - om); E = 2 * np.arctan(np.sqrt((1 - e) / (1 + e)) * np.tan(f / 2)); M = E - e * np.sin(E)
T0 = 2457936.875 + tp + (M % (2 * np.pi)) / (2 * np.pi) * P          # companion-in-front conjunction (BJD)
if len(sys.argv) > 9:   # optional: precomputed photometry (.npy rows t, flux, sector), e.g. from tess_cut.py; optional sectors to drop
    t, fl, sec = np.load(sys.argv[9]); drop = [int(x) for x in sys.argv[10].split(',')] if len(sys.argv) > 10 else []
    k = ~np.isin(sec, drop); t, fl, sec = t[k], fl[k], sec[k]
    for q in np.unique(sec):
        m = sec == q; med = np.median(fl[m]); mad = 1.4826 * np.median(np.abs(fl[m] - med)); bad = m & (np.abs(fl - med) > 5 * mad); fl[m] = fl[m] / med
        keep = ~bad; t, fl, sec = t[keep], fl[keep], sec[keep]
else:
    sr = lk.search_lightcurve(f'{ra} {dec}', radius=10, author=['SPOC', 'TESS-SPOC', 'QLP'])
    print(sr.table['mission', 'author', 'exptime'].to_pandas().groupby(['author']).size().to_dict() if len(sr) else 'no TESS light curves')
    best = {}
    for r in sr:
        s = r.mission[0]; a = r.author[0]; rank = {'SPOC': 0, 'TESS-SPOC': 1, 'QLP': 2}[a]
        if s not in best or rank < best[s][0]: best[s] = (rank, r)
    T, F, S = [], [], []
    for s, (rank, r) in sorted(best.items()):
        try: lc = r.download(quality_bitmask='hard')
        except Exception as ex: print('skip', s, ex); continue
        col = 'pdcsap_flux' if 'pdcsap_flux' in lc.colnames and np.isfinite(np.asarray(lc['pdcsap_flux'].value, float)).sum() > 100 else 'flux'
        t = np.asarray(lc.time.value, float) + 2457000; fl = np.asarray(lc[col].value, float); ok = np.isfinite(t) & np.isfinite(fl)
        t, fl = t[ok], fl[ok] / np.nanmedian(fl[ok]); ok = np.abs(fl - np.median(fl)) < 5 * 1.4826 * np.median(np.abs(fl - np.median(fl)))
        T.append(t[ok]); F.append(fl[ok]); S.append(np.full(ok.sum(), len(T) - 1)); print(s, r.author[0], ok.sum(), 'pts')
    t, fl, sec = np.concatenate(T), np.concatenate(F), np.concatenate(S)
    np.save(f'../../.moonshot-local/tess_{sid}.npy', np.vstack([t, fl, sec]))
ph = ((t - T0) / P) % 1
def design(t, ph, sec, box=None):
    cols = []
    for k in np.unique(sec):
        m = sec == k; tm = (t - t[m].mean()) / 10
        for p in range(4): cols.append(np.where(m, tm ** p, 0))
    cols += [np.cos(2 * np.pi * ph), np.sin(2 * np.pi * ph), np.cos(4 * np.pi * ph), np.sin(4 * np.pi * ph)]
    if box is not None: cols.append(box)
    return np.vstack(cols).T
w = dur / 24 / P / 2
dph = lambda c: (ph - c + 0.5) % 1 - 0.5
for name, c in [('flare/transit at phase 0', 0.0), ('eclipse at phase 0.5', 0.5)]:
    box = (np.abs(dph(c)) < w).astype(float)
    X = design(t, ph, sec, box); beta, *_ = np.linalg.lstsq(X, fl, rcond=None); res = fl - X @ beta
    sig = 1.4826 * np.median(np.abs(res - np.median(res))); cov = np.linalg.pinv(X.T @ X) * sig ** 2; err = np.sqrt(np.diag(cov))
    h = beta[-5:-1] * 1e6; he = err[-5:-1] * 1e6
    if c == 0: print(f'T0 {T0:.4f}  N {len(t)}  point rms {sig*1e6:.0f} ppm\n  reflection cos2pi {h[0]:.0f}±{he[0]:.0f} | beaming sin2pi {h[1]:.0f}±{he[1]:.0f} | ellipsoidal cos4pi {h[2]:.0f}±{he[2]:.0f} | sin4pi {h[3]:.0f}±{he[3]:.0f} ppm')
    print(f'  {name}: box amplitude {beta[-1]*1e6:+.0f} ± {err[-1]*1e6:.0f} ppm (n in box {int(box.sum())})')
    # empirical null: same box at 200 random phases
    nul = []
    for c2 in np.random.default_rng(1).uniform(0, 1, 200):
        b2 = (np.abs(dph(c2)) < w).astype(float); X2 = design(t, ph, sec, b2); nul.append(np.linalg.lstsq(X2, fl, rcond=None)[0][-1])
    print(f'     empirical null sd {np.std(nul)*1e6:.0f} ppm')
