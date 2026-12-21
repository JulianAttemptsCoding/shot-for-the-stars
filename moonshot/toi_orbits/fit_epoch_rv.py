"""Phase-locked circular RV fit to Gaia DR4 epoch radial velocities at each TOI's TESS ephemeris.

Model: v(t) = gamma + a sin(2 pi phi) + b cos(2 pi phi), with phi = (t - T0)/P and T0 the TESS mid-transit time.
For a transiting companion the star's RV is gamma - K sin(2 pi phi), so K_lock = -a. The quadrature term b
should be consistent with 0; |b| >> 0 means the RV signal is not phased like the transit, e.g. it comes from
another star or another orbit. Errors are scaled up by sqrt(reduced chi2) when that exceeds 1.
Gaia epoch time obs_time_rv is BJD(TCB) - 2455197.5; TCB-TDB (~16 s) is negligible here.
Only epochs with rv_validity_flag true and rv_outlier_condition == 0 are used; >= 6 required.
Companion mass from K_lock (sin i = 1, circular) with the TOI stellar mass (1 Msun if missing).
Writes data/toi_epoch_rv_fits.csv.
"""
import numpy as np, pandas as pd

toi = pd.read_csv('../gaia_transits/data/toi.txt', sep='|', dtype=str)
num = lambda c: pd.to_numeric(toi[c], errors='coerce')
toi = pd.DataFrame(dict(toi=toi['TOI'], tic=toi['TIC ID'], tfop=toi['TFOPWG Disposition'], tess=toi['TESS Disposition'],
                        P=num('Period (days)'), T0=num('Epoch (BJD)'), eP=num('Period (days) err'), eT0=num('Epoch (BJD) err'), mstar=num('Stellar Mass (M_Sun)'), rp_re=num('Planet Radius (R_Earth)'),
                        depth=num('Depth (ppm)'), comments=toi['Comments']))
ids = pd.read_csv('data/toi_gaia_rvs.csv', dtype={'tic': str, 'gaia': str})[['tic', 'gaia', 'rv_nb_transits', 'rv_chisq_pvalue', 'rv_amplitude_robust']]
toi = toi.merge(ids, on='tic', how='left')
e = pd.read_csv('data/epoch_rv.csv.gz', dtype={'source_id': str}, low_memory=False)
ok = (e.rv_validity_flag.astype(str).str.lower() == 'true') & np.isfinite(e.radial_velocity) & np.isfinite(e.radial_velocity_error) \
     & (e.rv_outlier_condition.fillna(0) == 0) & (e.radial_velocity_error > 0)
e = e[ok]
groups = {k: g for k, g in e.groupby('source_id')}
rows = []
for r in toi.itertuples():
    g = groups.get(r.gaia)
    if g is None or not (r.P > 0) or not np.isfinite(r.T0) or len(g) < 6:
        continue
    t = g.obs_time_rv.values + 2455197.5; v = g.radial_velocity.values; s = g.radial_velocity_error.values
    ph = 2 * np.pi * (t - r.T0) / r.P
    A = np.vstack([np.ones_like(t), np.sin(ph), np.cos(ph)]).T; W = 1 / s ** 2
    cov = np.linalg.inv(A.T @ (A * W[:, None])); c = cov @ (A.T @ (W * v))
    res = v - A @ c; chi2 = np.sum(W * res ** 2); dof = len(t) - 3
    scale = max(1.0, chi2 / dof) if dof > 0 else np.nan
    cov = cov * scale
    c0 = np.sum(W * v) / np.sum(W); chi2_0 = np.sum(W * (v - c0) ** 2)
    N = np.median(t - r.T0) / r.P; eph = np.hypot(r.eT0 if np.isfinite(r.eT0) else 0, N * (r.eP if np.isfinite(r.eP) else 0)) / r.P
    K = -c[1]; eK = np.sqrt(cov[1, 1]); B = c[2]; eB = np.sqrt(cov[2, 2])
    rows.append(dict(toi=r.toi, tic=r.tic, gaia=r.gaia, tfop=r.tfop, tess=r.tess, P=r.P, n_rv=len(t), K_lock=K, K_err=eK, K_sig=K / eK,
                     quad=B, quad_err=eB, quad_sig=B / eB, chi2_red=chi2 / dof if dof > 0 else np.nan, dchi2=chi2_0 - chi2, mstar=r.mstar,
                     rp_re=r.rp_re, depth=r.depth, ephem_phase_err=eph, comments=r.comments))
f = pd.DataFrame(rows)
M1 = f.mstar.where(f.mstar > 0, 1.0)
def m2_of(K):
    fm = 1.0361e-7 * np.clip(K, 0, None) ** 3 * f.P
    m2 = np.cbrt(fm * M1 ** 2)
    for _ in range(30):
        m2 = np.cbrt(fm * (M1 + m2) ** 2)
    return m2 * 1047.6
f['m2_mjup'] = m2_of(f.K_lock); f['m2_lo'] = m2_of(f.K_lock - f.K_err); f['m2_hi'] = m2_of(f.K_lock + f.K_err)
f['m2_95ul'] = m2_of(f.K_lock.clip(lower=0) + 2 * f.K_err)
f.to_csv('data/toi_epoch_rv_fits.csv', index=False)
print('TOIs fitted', len(f), '| K_sig>5 & |quad_sig|<3:', ((f.K_sig > 5) & (f.quad_sig.abs() < 3)).sum())
