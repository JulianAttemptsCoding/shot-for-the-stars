"""What do velocity errors alone produce? Uses the real DR4 epoch times and errors of the stars in erv_dir (EPOCH_PARAMETERS_RVS files).
A. real velocities at the catalogue period: chi2_red from the epochs against chi2_red recovered from the catalogue gof (checks the un-rescaling).
B. circular orbit with the catalogue K and P + noise, refitted with a Kepler orbit near P: median e.
C. constant star + noise: best period 0.25-4 /d (sine fit), 3 best peaks refitted with a Kepler orbit, K error multiplied by sqrt(chi2_red) as DR4 does.
A simplified stand-in for the DR4 pipeline (no outlier rejection, no filters). usage: noise_sim.py sample.csv erv_dir [max_stars] [--b]     (--b: only A and B, random subset)"""
import sys, os, glob, io, time, zipfile, numpy as np, pandas as pd
T0 = time.process_time(); G = pd.read_csv(sys.argv[1]).drop_duplicates('source_id').set_index('source_id'); H = os.path.dirname(os.path.abspath(__file__)); mx = int(sys.argv[3]) if len(sys.argv) > 3 else 999
S = pd.read_csv(H + '/../transit_rate.csv'); I = set(S[S.dwarf & (S.n_sectors > 0) & (S.period < 2)].source_id); rng = np.random.default_rng(11)
E, TH = np.meshgrid([0, .05, .1, .15, .2, .3, .4, .5, .6, .7, .8, .9], np.arange(24) / 24, indexing='ij'); E, TH = np.r_[0, E[1:].ravel()], np.r_[0, TH[1:].ravel()]
def basis(t, w, P):                                     # weighted, orthonormal basis of (cos nu, sin nu, 1) for every (e, T0) at period P
    M = 2 * np.pi * (t[None] / P - TH[:, None]); e = E[:, None]; x = M + e * np.sin(M)
    for _ in range(12): x -= (x - e * np.sin(x) - M) / (1 - e * np.cos(x))
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(x / 2), np.sqrt(1 - e) * np.cos(x / 2)); return np.linalg.qr(np.stack([np.cos(nu), np.sin(nu), np.ones_like(nu)], 2) * w[None, :, None])
def kepler(t, V, w, Ps):                                # V (n, R): best chi2, e, K, sigma_K for each column
    n, R = V.shape; best = np.full(R, np.inf); out = np.zeros((R, 4)); y = V * w[:, None]; yy = (y ** 2).sum(0)
    for P in Ps:
        Q, U = basis(t, w, P); c = np.einsum('gnk,nr->gkr', Q, y); x = yy - (c ** 2).sum(1); j = x.argmin(0)
        for r in np.flatnonzero(x[j, np.arange(R)] < best):
            g = j[r]; Ui = np.linalg.inv(U[g]); p = Ui @ c[g][:, r]; C = Ui @ Ui.T; K = np.hypot(p[0], p[1]); u = p[:2] / K; best[r] = x[g, r]; out[r] = E[g], K, np.sqrt(u @ C[:2, :2] @ u), P
    return best, out
def search(t, V, w, k=3):                               # floating-mean sine periodogram, k best separate peaks per column
    f = np.arange(.25, 4, 1 / (4 * np.ptp(t))); a = 2 * np.pi * f[:, None] * t[None]; W = w ** 2 / (w ** 2).sum(); C, D = np.cos(a), np.sin(a); mc, ms = C @ W, D @ W; Y = V - W @ V; yc, ys = C @ (W[:, None] * Y), D @ (W[:, None] * Y)
    cc, ss, cs = (C * C) @ W - mc ** 2, (D * D) @ W - ms ** 2, (C * D) @ W - mc * ms; p = (ss[:, None] * yc ** 2 + cc[:, None] * ys ** 2 - 2 * cs[:, None] * yc * ys) / np.maximum(cc * ss - cs ** 2, 1e-4)[:, None]; o = []
    for r in range(V.shape[1]):
        q = p[:, r].copy(); L = []
        for _ in range(k): i = q.argmax(); L.append(1 / f[i]); q[max(0, i - 6):i + 7] = -1
        o.append(L)
    return o
rows = []; ns = 0
for z in sorted(glob.glob(sys.argv[2] + '/*.zip')):
    Z = zipfile.ZipFile(z)
    for m in Z.namelist():
        if '--b' in sys.argv and rng.random() > .4: continue
        d = pd.read_csv(io.BytesIO(Z.read(m)), usecols=['source_id', 'rv_validity_flag', 'radial_velocity', 'radial_velocity_error', 'obs_time_rv', 'outlier_status']); d = d[(d.rv_validity_flag.astype(str).str.lower() == 'true') & (d.outlier_status == 0) & d.radial_velocity.notna() & (d.radial_velocity_error > 0)]
        if len(d) < 12 or d.source_id.iloc[0] not in G.index or ns >= mx: continue
        s = d.source_id.iloc[0]; g = G.loc[s]; ns += 1; t = d.obs_time_rv.values - d.obs_time_rv.mean(); w = 1 / d.radial_velocity_error.values; n = len(t); P = g.period; Ps = 1 / (1 / P + np.linspace(-.5, .5, 5) / np.ptp(t))
        x, o = kepler(t, d.radial_velocity.values[:, None], w, Ps); r = dict(source_id=s, ours=s in I, m2sini=g.m2sini, P=P, n=n, n_cat=g.n, e_cat=g.eccentricity, K_cat=g.K, sig=g.significance, sig0=g.sig0, chi2r_cat=g.chi2r, chi2r_A=x[0] / (n - 6), e_A=o[0, 0], K_A=o[0, 1], sig0_A=o[0, 1] / o[0, 2])
        y = g.K * np.cos(2 * np.pi * (t[:, None] / P + rng.random(8))) + rng.normal(size=(n, 8)) / w[:, None]; x, o = kepler(t, y, w, Ps); r.update({f'e_B{k}': v for k, v in enumerate(o[:, 0])})
        y = rng.normal(size=(n, 2)) / w[:, None]
        for k, L in enumerate(search(t, y, w) if '--b' not in sys.argv else []): x, o = kepler(t, y[:, [k]], w, L); c = x[0] / (n - 6); r.update({f'chi2r_C{k}': c, f'e_C{k}': o[0, 0], f'K_C{k}': o[0, 1], f'P_C{k}': o[0, 3], f'sig0_C{k}': o[0, 1] / o[0, 2], f'sig_C{k}': o[0, 1] / o[0, 2] / np.sqrt(c), f'm1_C{k}': g.m1})
        rows.append(r)
R = pd.DataFrame(rows); R.to_csv(H + '/noise_sim.csv', index=False, float_format='%.4g'); md = lambda x: f'{np.nanmedian(x):.2f}'
for l, q in (('our 13-80 M_J, P < 2 d', R[R.ours]), ('all other stars with epochs', R[~R.ours])):
    if not len(q): continue
    if '--b' in sys.argv: ok = q.n == q.n_cat; print(f'{l}: {len(q)} stars (epoch count equal to the catalogue in {ok.sum()})\n  A those: chi2_red epochs {md(q[ok].chi2r_A)} vs gof {md(q[ok].chi2r_cat)}, un-rescaled significance {md(q[ok].sig0_A)} vs {md(q[ok].sig0)}, e {md(q[ok].e_A)} vs {md(q[ok].e_cat)}\n  B circular truth + noise: median e {md(q.filter(like="e_B").values)}; catalogue median e of the same stars {md(q.e_cat)}'); continue
    lng = {k: np.r_[q[f'{k}_C0'], q[f'{k}_C1']] for k in ('chi2r', 'e', 'K', 'P', 'sig0', 'sig', 'm1')}; f = 1.0361e-7 * lng['K'] ** 3 * lng['P'] * (1 - lng['e'] ** 2) ** 1.5; M = np.cbrt(f * lng['m1'] ** 2)
    for _ in range(20): M = np.cbrt(f * (lng['m1'] + M) ** 2)
    M *= 1047.57; h = lng['sig'] > 10; big = q.n > 20
    print(f'{l}: {len(q)} stars, median n {q.n.median():.0f}\n  A real data: chi2_red from epochs {md(q.chi2r_A)}, from catalogue gof {md(q.chi2r_cat)}; un-rescaled significance {md(q.sig0_A)} vs {md(q.sig0)}; e {md(q.e_A)} vs catalogue {md(q.e_cat)}')
    print(f'  B circular truth: median e {md(q.filter(like="e_B").values)}\n  C constant star: rescaled significance > 10 in {h.mean():.0%} (n <= 20: {(h & np.r_[~big, ~big]).sum()}/{2 * (~big).sum()}, n > 20: {(h & np.r_[big, big]).sum()}/{2 * big.sum()}); those have chi2_red {md(lng["chi2r"][h])}, sig0 {md(lng["sig0"][h])}, e {md(lng["e"][h])}, K {md(lng["K"][h])}, P < 2 d {(lng["P"][h] < 2).mean():.0%}, 13-80 M_J {((M[h] > 13) & (M[h] < 80)).mean():.0%}')
print('CPU s', round(time.process_time() - T0, 1), 'stars', ns)
