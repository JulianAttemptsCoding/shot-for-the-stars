"""Control: refit every host's Gaia epoch RVs at a random other TOI's (P, T0) and count detections that pass the
brown-dwarf selection (K_sig > 5, |quad_sig| < 3, chi2_red < 2, n_rv >= 20, m2 < 90 M_J). Compares with the real ephemerides."""
import numpy as np, pandas as pd
rng = np.random.default_rng(1)
f = pd.read_csv('data/toi_epoch_rv_fits.csv', dtype={'gaia': str})
toi = pd.read_csv('../gaia_transits/data/toi.txt', sep='|', dtype=str)
T0s = pd.to_numeric(toi['Epoch (BJD)'], errors='coerce').values; Ps = pd.to_numeric(toi['Period (days)'], errors='coerce').values
okp = np.isfinite(T0s) & (Ps > 0); T0s, Ps = T0s[okp], Ps[okp]
e = pd.read_csv('data/epoch_rv.csv.gz', dtype={'source_id': str}, low_memory=False)
ok = (e.rv_validity_flag.astype(str).str.lower() == 'true') & np.isfinite(e.radial_velocity) & np.isfinite(e.radial_velocity_error) \
     & (e.rv_outlier_condition.fillna(0) == 0) & (e.radial_velocity_error > 0)
G = {k: (g.obs_time_rv.values + 2455197.5, g.radial_velocity.values, g.radial_velocity_error.values) for k, g in e[ok].groupby('source_id')}
def fit(t, v, s, P, T0):
    ph = 2 * np.pi * (t - T0) / P
    A = np.vstack([np.ones_like(t), np.sin(ph), np.cos(ph)]).T; W = 1 / s ** 2
    cov = np.linalg.inv(A.T @ (A * W[:, None])); c = cov @ (A.T @ (W * v))
    chi2 = np.sum(W * (v - A @ c) ** 2); dof = len(t) - 3; cov *= max(1, chi2 / dof)
    return -c[1] / np.sqrt(cov[1, 1]), c[2] / np.sqrt(cov[2, 2]), chi2 / dof, -c[1]
def m2(K, P, M1=1.0):
    fm = 1.0361e-7 * max(K, 0) ** 3 * P; x = np.cbrt(fm * M1 ** 2)
    for _ in range(30): x = np.cbrt(fm * (M1 + x) ** 2)
    return x * 1047.6
hosts = f.drop_duplicates('gaia')
hosts = hosts[hosts.gaia.isin(G)]
real = ((f.K_sig > 5) & (f.quad_sig.abs() < 3) & (f.chi2_red < 2) & (f.n_rv >= 20) & (f.m2_mjup < 90)).sum()
counts = []
for trial in range(5):
    n = 0
    for h in hosts.itertuples():
        t, v, s = G[h.gaia]
        if len(t) < 20: continue
        j = rng.integers(len(Ps)); P = Ps[j]; T0 = T0s[j]
        if abs(P / h.P - 1) < 0.02: continue
        ks, qs, c2, K = fit(t, v, s, P, T0)
        if ks > 5 and abs(qs) < 3 and c2 < 2 and m2(K, P, h.mstar if h.mstar > 0 else 1.0) < 90: n += 1
    counts.append(n); print('trial', trial, 'false detections', n, flush=True)
print(f'hosts {len(hosts)} | real clean BD-mass detections {real} | shuffled mean {np.mean(counts):.1f} (per trial {counts})')
