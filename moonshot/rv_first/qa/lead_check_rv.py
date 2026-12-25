"""Second, separately written check of two results in VERDICT.md (24 Dec 2026).
Test 1: do the velocities that DR4 left out follow the published orbit better than the same orbit shifted to random phases? No error model needed.
Test 2: K / sigma_K straight from the used epochs (full 6-parameter covariance), against the catalogue significance and the un-rescaling formula.
usage: lead_check_rv.py sample.csv star_table.csv erv_dir [erv_dir2 ...]"""
import sys, glob, io, zipfile, numpy as np, pandas as pd
S = pd.read_csv(sys.argv[1]).drop_duplicates('source_id').set_index('source_id'); T537 = set(pd.read_csv(sys.argv[2]).source_id); rng = np.random.default_rng(7); NS = 1000
def model(t, P, e, w, tp, K, g):
    M = 2 * np.pi * (((t - tp) / P) % 1); lo, hi = np.zeros_like(M), np.full_like(M, 2 * np.pi)          # Kepler's equation by bisection
    for _ in range(45): mid = (lo + hi) / 2; up = mid - e * np.sin(mid) < M; lo, hi = np.where(up, mid, lo), np.where(up, hi, mid)
    E = (lo + hi) / 2; cf = (np.cos(E) - e) / (1 - e * np.cos(E)); sf = np.sqrt(1 - e * e) * np.sin(E) / (1 - e * np.cos(E)); return g + K * (np.cos(w) * cf - np.sin(w) * sf + e * np.cos(w))
def corr(a, b): a = a - a.mean(-1, keepdims=True); b = b - b.mean(); return (a * b).sum(-1) / np.sqrt((a * a).sum(-1) * (b * b).sum())
rows, null, seen = [], {}, set()
for z in sorted(sum((glob.glob(d + '/*.zip') for d in sys.argv[3:]), [])):
    with zipfile.ZipFile(z) as Z:
        for m in Z.namelist():
            d = pd.read_csv(io.BytesIO(Z.read(m)), usecols=['source_id', 'rv_validity_flag', 'outlier_status', 'radial_velocity', 'radial_velocity_error', 'radial_velocity_status', 'obs_time_rv'])
            if not len(d): continue
            s = int(d.source_id.iloc[0])
            if s in seen or s not in S.index: continue
            seen.add(s); g = S.loc[s]; ok = d.rv_validity_flag.astype(str).str.lower().eq('true') & d.outlier_status.eq(0) & d.radial_velocity_error.gt(0) & d.radial_velocity.notna(); d = d[ok]
            left = np.array([(int(x) >> 56) & 1 for x in d.radial_velocity_status], bool); t = d.obs_time_rv.values.astype(float) + 2455197.5 - 2457936.875; v, sv = d.radial_velocity.values, d.radial_velocity_error.values
            p = (g.period, g.eccentricity, np.radians(g.arg_periastron), g.t_periastron, g.K, 0.); grp = 'targets' if s in T537 else ('control' if g.m2sini > 150 else None)
            if grp is None or (~left).sum() != g.n: continue
            u, wt = ~left, 1 / sv[~left]; r = v[u] - model(t[u], *p); r = r - np.average(r, weights=wt ** 2); N = u.sum()
            J = np.empty((N, 6)); base = model(t[u], *p)
            for k, h in enumerate((1e-7, 1e-4, 1e-4, 1e-4, 1e-3, 1.)): q = list(p); q[k] += h; J[:, k] = (model(t[u], *q) - base) / h
            sc = np.abs(J).max(0) + 1e-30; C = np.linalg.pinv((J / sc * wt[:, None]).T @ (J / sc * wt[:, None])); eK = np.sqrt(C[4, 4]) / sc[4]
            row = dict(source_id=s, grp=grp, cat=g.significance, formula=g.sig0, direct=g.K / eK, chi2r_direct=(r * r * wt ** 2).sum() / (N - 6), chi2r_formula=g.chi2r, n_left=int(left.sum()))
            if left.sum() >= 4:
                x = v[left]; md = np.median(x); keep = np.abs(x - md) < 5 * 1.4826 * np.median(np.abs(x - md)) + 1.5 * g.K; tl, x = t[left][keep], x[keep]
                if len(x) >= 4: sh = rng.random(NS) * g.period; c0 = corr(model(tl, *p), x); cn = corr(model(tl[None, :] + sh[:, None], *p), x); row.update(r=c0, p=(1 + (cn >= c0).sum()) / (NS + 1)); null.setdefault(grp, []).append(cn)
            rows.append(row)
R = pd.DataFrame(rows); print('stars read', len(seen), '| usable', R.grp.value_counts().to_dict())
for k in ('targets', 'control'):
    q = R[R.grp == k]; a = q[q.r.notna()]; n = np.array(null[k]).mean(0)
    print(f'{k}: {len(a)} stars, {int(a.n_left.sum())} left-out velocities | mean correlation with the published orbit {a.r.mean():+.3f}; same orbits at random phases {n.mean():+.3f} +- {n.std():.3f} -> {(a.r.mean() - n.mean()) / n.std():+.1f} sigma | stars with p < 0.05: {(a.p < .05).sum()} (chance {0.05 * len(a):.1f}), median p {a.p.median():.2f}')
    print(f'   K/sigma_K from epochs / formula: median {np.median(q.direct / q.formula):.2f} (16-84%: {np.percentile(q.direct / q.formula, 16):.2f}-{np.percentile(q.direct / q.formula, 84):.2f}) | catalogue / epochs {np.median(q.cat / q.direct):.2f} | below 10: epochs {(q.direct < 10).mean():.0%}, formula {(q.formula < 10).mean():.0%}, catalogue {(q.cat < 10).mean():.0%} | chi2_red epochs {q.chi2r_direct.median():.2f}, formula {q.chi2r_formula.median():.2f}')
