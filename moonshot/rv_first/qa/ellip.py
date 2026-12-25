"""Ellipsoidal (tidal) phase test on raw TESS-SPOC light curves.
For every star, every group of sectors (split at gaps > 100 d) and both fluxes (SAP, PDCSAP): least-squares fit of three harmonics of the
Gaia period on top of a polynomial baseline per orbit segment (one order per max(2.5 d, 2.5 P)). Phase 0 = Gaia-predicted conjunction, so a
real close binary has a2 < 0, b2 = 0 (two minima per orbit, at the conjunctions). Noise per coefficient: the same fit, after removing the
fitted harmonics, at 60 wrong periods 0.75-1.25 P. Also the strongest photometric frequency (0.1-8 /d) and its amplitude. Amplitudes in ppm.
usage: python ellip.py sample.csv lc_dir out.csv [ids.csv] [--shift phase] [--pfac factor] [--budget s]     (--shift/--pfac: null tests)
Resumable: stars already in out.csv are skipped."""
import sys, os, glob, time, numpy as np, pandas as pd
T0 = time.time(); G = pd.read_csv(sys.argv[1], usecols=['source_id', 'period', 'tc']).set_index('source_id'); LC, OUT = sys.argv[2], sys.argv[3]
opt = lambda k, d: type(d)(sys.argv[sys.argv.index(k) + 1]) if k in sys.argv else d
SH, PF, BUD = opt('--shift', 0.0), opt('--pfac', 1.0), opt('--budget', 540.0)
only = set(pd.read_csv(sys.argv[4]).source_id) if len(sys.argv) > 4 and sys.argv[4].endswith('.csv') else None
done = set(pd.read_csv(OUT, usecols=['source_id']).source_id) if os.path.exists(OUT) else set(); F = {}
for f in os.listdir(LC):
    a, b = f[:-4].split('_'); a = int(a)
    if (only is None or a in only) and a in G.index and a not in done: F.setdefault(a, []).append((int(b), f'{LC}/{f}'))
def segs(t):                                            # contiguous stretches (gap > 0.75 d) of at least 3 d
    c = np.flatnonzero(np.diff(t) > 0.75) + 1; return [s for s in np.split(np.arange(len(t)), c) if len(s) > 60 and t[s[-1]] - t[s[0]] > 3]
class Fit:                                              # polynomials projected out per segment, one weight per segment
    def __init__(s, t, y, S, P):
        s.S, s.Q = S, []; s.i = np.concatenate(S); s.t = t[s.i]; s.e = np.cumsum([0] + [len(i) for i in S])
        for i in S:
            u = t[i]; n = 1 + int((u[-1] - u[0]) / max(2.5, 2.5 * P)); s.Q.append(np.linalg.qr(np.polynomial.legendre.legvander(2 * (u - u[0]) / (u[-1] - u[0]) - 1, n))[0])
        s.w = np.ones(len(s.t)); r = s.proj(y[s.i][:, None])[:, 0]
        for a, b in zip(s.e[:-1], s.e[1:]): s.w[a:b] = 1 / max(1.4826 * np.median(np.abs(r[a:b] - np.median(r[a:b]))), 1e-6)
        s.r = r
    def proj(s, v):
        o = np.empty_like(v)
        for q, a, b in zip(s.Q, s.e[:-1], s.e[1:]): o[a:b] = v[a:b] - q @ (q.T @ v[a:b])
        return o
    def solve(s, f0, r=None):
        z = np.exp(2j * np.pi * f0 * s.t); z2 = z * z; A = s.proj(np.stack([z.real, z.imag, z2.real, z2.imag, (z2 * z).real, (z2 * z).imag], 1)) * s.w[:, None]
        b = (s.r if r is None else r) * s.w; N = A.T @ A; return np.linalg.solve(N, A.T @ b), A, b, N
def clean(t, y, P):                                     # drop outliers against the harmonic + baseline model, 3 passes of 5 sigma
    for _ in range(3):
        S = segs(t)
        if not S: return t, y, S
        F_ = Fit(t, y, S, P); c, A, b, _n = F_.solve(1 / P); r = b - A @ c; r -= np.median(r); ok = np.abs(r) < 5 * 1.4826 * np.median(np.abs(r)); k = np.sort(F_.i[ok]); t, y = t[k], y[k]
        if ok.all(): break
    return t, y, segs(t)
rng = np.random.default_rng(5); rows = []; ns = 0
def flush():
    if rows: pd.DataFrame(rows).to_csv(OUT, mode='a', header=not os.path.exists(OUT), index=False); rows.clear()
for sid, L in sorted(F.items()):
    if time.time() - T0 > BUD: break
    g = G.loc[sid]; P = g.period * PF; L.sort(); Z = []; ns += 1
    for sec, f in L:
        z = np.load(f)
        if len(z['t']) > 100: Z.append((sec, z['t'], z['b'], z['meta']))
    grp = []
    for a in Z:
        if not grp or a[1][0] - grp[-1][-1][1][-1] > 100: grp.append([])
        grp[-1].append(a)
    if not grp: rows.append(dict(source_id=sid, flux='none'))
    for gi, q in enumerate(grp):
        t = np.concatenate([a[1] for a in q]); t0 = 0.5 * (t[0] + t[-1]); Nc = np.round((t0 + 2457000 - g.tc) / g.period); Tc = g.tc + Nc * g.period - 2457000 + SH * g.period
        for col, name in ((0, 'SAP'), (1, 'PDC')):
            y = np.concatenate([(a[2][:, col] - 1) / (a[3][0] if name == 'SAP' and np.isfinite(a[3][0]) else 1) for a in q]).astype(float) * 1e6
            nn = np.concatenate([a[2][:, 2 + col] / np.nanmax(a[2][:, 2 + col]) for a in q]); ok = np.isfinite(y) & (nn > 0.4); tt, yy = t[ok] - Tc, y[ok]; o = np.argsort(tt); tt, yy, S = clean(tt[o], yy[o], P)
            if len(S) == 0 or sum(len(i) for i in S) < 150: continue
            Ft = Fit(tt, yy, S, P); c, A, b, N = Ft.solve(1 / P); res = b - A @ c; m = len(b); e = np.sqrt(np.diag(np.linalg.inv(N)) * res.var() * m / (m - 6)); pre = res / Ft.w
            W = np.array([Ft.solve(x, pre)[0] for x in rng.uniform(0.75, 1.25, 60) / P]); s1, s2, s3 = (np.sqrt((W[:, 2 * k:2 * k + 2] ** 2).mean()) for k in range(3)); fap = (np.hypot(W[:, 2], W[:, 3]) >= np.hypot(c[2], c[3])).mean()
            r = dict(source_id=sid, flux=name, group=gi, s_first=q[0][0], s_last=q[-1][0], nsec=len(q), npts=m, tmid=t0, Ncyc=Nc, a1=c[0], b1=c[1], a2=c[2], b2=c[3], a3=c[4], b3=c[5], e2=(e[2] + e[3]) / 2, s1=s1, s2=s2, s3=s3, fap2=fap,
                     rms=1.4826 * np.median(np.abs(pre)), crowd=np.nanmedian([a[3][0] for a in q]), tmag=q[0][3][2])
            k = np.round((Ft.t - Ft.t[0]) * 48).astype(int); x = np.zeros(k[-1] + 1); wt = np.zeros(k[-1] + 1); np.add.at(x, k, Ft.r * Ft.w ** 2); np.add.at(wt, k, Ft.w ** 2)   # amplitude spectrum by zero-padded FFT
            nf = int(2 ** np.ceil(np.log2(6 * max(len(x), 1440)))); am = 2 * np.abs(np.fft.rfft(x, nf)) / wt.sum(); fg = np.fft.rfftfreq(nf, 1 / 48); u = (fg > 0.1) & (fg < 8); fg, am = fg[u], am[u]; j = np.argmax(am)
            near, near2 = (np.abs(fg * P - h) < 0.05 for h in (1, 2)); r.update(fpk=fg[j], apk=am[j], anear=am[near].max(), anear2=am[near2].max(), amed=np.median(am)); rows.append(r)
    if ns % 20 == 0: flush(); print(ns, len(F), f'{time.time() - T0:.0f} s', flush=True)
flush(); print('stars done now', ns, 'of', len(F), f'| {time.time() - T0:.0f} s')
