"""Fold Gaia DR4 epoch G photometry at the SB1 period; fit reflection/beaming (1st harmonic) and ellipsoidal (2nd harmonic).
Phase 0 = companion in front. Usage: gaia_phot_fold.py epoch_phot.csv P T0_BJD"""
import sys, numpy as np, pandas as pd
d = pd.read_csv(sys.argv[1]); P, T0 = float(sys.argv[2]), float(sys.argv[3])
ok = d.g_transit_flux.notna() & (d.rejected_by_photometry.astype(str).str.lower() != 'true') & (d.variability_flag_g_reject.astype(str).str.lower() != 'true')
d = d[ok]; t = d.g_transit_time.values + 2455197.5; f = d.g_transit_flux.values; f = f / np.median(f); e = d.g_transit_flux_error.values / np.median(d.g_transit_flux.values)
ph = ((t - T0) / P) % 1
X = np.vstack([np.ones_like(t), np.cos(2 * np.pi * ph), np.sin(2 * np.pi * ph), np.cos(4 * np.pi * ph), np.sin(4 * np.pi * ph)]).T
w = 1 / e ** 2; A = X.T @ (X * w[:, None]); b = np.linalg.solve(A, X.T @ (w * f)); r = f - X @ b
chi = np.sum(w * r ** 2) / (len(f) - 5); C = np.linalg.inv(A) * max(chi, 1); err = np.sqrt(np.diag(C))
print(f'N {len(f)}  median err {np.median(e)*1e6:.0f} ppm  rms {np.std(r)*1e6:.0f} ppm  chi2/dof {chi:.2f}')
for n, i in [('reflection cos2pi', 1), ('beaming sin2pi', 2), ('ellipsoidal cos4pi', 3), ('sin4pi', 4)]: print(f'  {n}: {b[i]*1e6:+.0f} ± {err[i]*1e6:.0f} ppm')
# BP and RP too (color dependence: spots vs beaming)
for band in ['bp', 'rp']:
    m = d[f'{band}_flux'].notna(); tt = d.loc[m, f'{band}_obs_time'].values + 2455197.5; ff = d.loc[m, f'{band}_flux'].values; ff = ff / np.median(ff)
    pp = ((tt - T0) / P) % 1; XX = np.vstack([np.ones_like(tt), np.cos(2 * np.pi * pp), np.sin(2 * np.pi * pp), np.cos(4 * np.pi * pp), np.sin(4 * np.pi * pp)]).T
    bb, *_ = np.linalg.lstsq(XX, ff, rcond=None); rr = ff - XX @ bb; ee = np.sqrt(np.diag(np.linalg.pinv(XX.T @ XX))) * np.std(rr)
    print(f'  {band.upper()} (N {m.sum()}): cos2 {bb[1]*1e6:+.0f}±{ee[1]*1e6:.0f} sin2 {bb[2]*1e6:+.0f}±{ee[2]*1e6:.0f} cos4 {bb[3]*1e6:+.0f}±{ee[3]*1e6:.0f} ppm')
