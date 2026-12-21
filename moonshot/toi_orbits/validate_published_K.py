"""Compare Gaia DR4 epoch-RV phase-locked K (fit_epoch_rv.py) with published RV semi-amplitudes
(NASA Exoplanet Archive pscomppars, pl_rvamp > 300 m/s) for TOIs matched by TIC id."""
import pandas as pd, numpy as np
a = pd.read_csv('data/archive_rvamp.csv')
a['tic'] = a.tic_id.str.replace('TIC ', '').astype('int64')
f = pd.read_csv('data/toi_epoch_rv_fits.csv')
m = f.merge(a, on='tic')
m = m[np.abs(m.P / m.pl_orbper - 1) < 0.01]            # same companion
m['Kpub'] = m.pl_rvamp / 1e3; m['eKpub'] = (m.pl_rvamperr1 - m.pl_rvamperr2) / 2e3
m['pull'] = (m.K_lock - m.Kpub) / np.hypot(m.K_err, m.eKpub.fillna(0))
m['ratio'] = m.K_lock / m.Kpub
ok = m[(m.chi2_red < 2) & (m.n_rv >= 20) & (m.ephem_phase_err < 0.1)]
det = ok[ok.Kpub > 3 * ok.K_err]
print(f'matched {len(m)} | clean {len(ok)} | K_pub > 3 sigma_Gaia {len(det)}')
print('pull median %.2f, robust sd %.2f' % (ok.pull.median(), 1.4826 * np.median(np.abs(ok.pull - ok.pull.median()))))
print('ratio (det) median %.3f, robust sd %.3f' % (det.ratio.median(), 1.4826 * np.median(np.abs(det.ratio - det.ratio.median()))))
print('|pull|>3:', (ok.pull.abs() > 3).sum())
cols = ['toi', 'pl_name', 'P', 'n_rv', 'Kpub', 'eKpub', 'K_lock', 'K_err', 'pull', 'quad_sig', 'chi2_red', 'pl_bmassj']
out = m.sort_values('Kpub', ascending=False)[cols]
out.to_csv('data/validation_published_K.csv', index=False)
print(out[out.Kpub > 1].round(3).to_string(index=False))
print('outliers:'); print(ok[ok.pull.abs() > 3][cols].round(3).to_string(index=False))
