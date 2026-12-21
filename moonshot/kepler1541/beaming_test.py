"""Doppler beaming / ellipsoidal test for Kepler-1541 (KIC 10714072) in Kepler long-cadence photometry.
Per quarter: normalise, mask the KOI events, fit a cubic trend + sin/cos at P and P/2. Report the inverse-variance mean
and the quarter-to-quarter scatter. Phase 0 = KOI event. In the antiphase geometry the star's RV is gamma + K sin(2 pi phi),
so beaming (flux proportional to -v_r) gives F = -A_beam sin(2 pi phi): maximum at phase 0.75. Ellipsoidal gives -A_ell cos(4 pi phi).
Control: the same fit at 200 trial periods between 3 and 20 d (scrambled phase) gives the null amplitude distribution."""
import sys, warnings, numpy as np, lightkurve as lk
warnings.filterwarnings('ignore')
P, T0, dur = 8.4069941, 2457934.0865 - 2454833, 1.866 / 24
sr = lk.search_lightcurve('KIC 10714072', mission='Kepler', cadence='long', author='Kepler')
Q = []
for x in sr:
    lc = x.download(quality_bitmask='hard'); col = sys.argv[1] if len(sys.argv) > 1 else 'pdcsap_flux'
    t = np.asarray(lc.time.value, float); f = np.asarray(lc[col].value, float); ok = np.isfinite(f) & np.isfinite(t)
    Q.append((t[ok], f[ok] / np.nanmedian(f[ok])))
def fit(Pt, T0t):
    rows = []
    for t, f in Q:
        ph = (t - T0t) / Pt; x = ((ph + 0.5) % 1 - 0.5) * Pt; m = np.abs(x) > 1.0 * dur
        tt = (t - t.mean()) / (t.max() - t.min() + 1e-9)
        X = np.vstack([np.ones_like(t), tt, tt**2, tt**3, np.sin(2*np.pi*ph), np.cos(2*np.pi*ph), np.sin(4*np.pi*ph), np.cos(4*np.pi*ph)]).T
        if m.sum() < 500 or (t.max() - t.min()) < 1.2 * Pt: continue
        b, *_ = np.linalg.lstsq(X[m], f[m], rcond=None); r = f[m] - X[m] @ b
        C = np.linalg.inv(X[m].T @ X[m]) * np.var(r); rows.append((b[4:], np.sqrt(np.diag(C))[4:]))
    B = np.array([r[0] for r in rows]); E = np.array([r[1] for r in rows]); w = 1 / E**2
    mu = (B * w).sum(0) / w.sum(0); sc = B.std(0) / np.sqrt(len(B))
    return mu * 1e6, sc * 1e6, len(B), B * 1e6
mu, sc, n, B = fit(P, T0)
names = ['sin1', 'cos1', 'sin2', 'cos2']
print(f'quarters used {n}; amplitudes (ppm), mean ± (quarter scatter / sqrt N):')
print('  ' + '  '.join(f'{k} {m:+.0f} ± {s:.0f}' for k, m, s in zip(names, mu, sc)))
print('  sin1 per quarter:', np.round(B[:, 0]).astype(int).tolist())
rng = np.random.default_rng(2); null = []
for Pt in rng.uniform(3, 20, 120):
    if abs(Pt / P - 1) < 0.05 or abs(Pt / (P / 2) - 1) < 0.05 or abs(Pt / (2 * P) - 1) < 0.05: continue
    m_, s_, _, _ = fit(Pt, T0 + rng.uniform(0, Pt)); null.append(np.hypot(m_[0], m_[1]))
null = np.array(null)
A1 = np.hypot(mu[0], mu[1]); print(f'P-term amplitude {A1:.0f} ppm at phase-angle {np.degrees(np.arctan2(mu[1], mu[0])):.0f} deg (pure -sin => 180); null amplitudes at other periods: median {np.median(null):.0f}, 95% {np.percentile(null, 95):.0f}, max {null.max():.0f} ppm')
