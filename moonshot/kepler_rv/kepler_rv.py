"""Gaia DR4 epoch RVs phase-locked at Kepler / K2 transit ephemerides.
  python kepler_rv.py fetch  -> ../../.moonshot-local/epoch_rv_kepler/*.zip
  python kepler_rv.py fit    -> data/kepler_epoch_rv_fits.csv (same model as ../toi_orbits/fit_epoch_rv.py)
"""
import io, os, sys, time, zipfile, warnings
import numpy as np, pandas as pd, requests
from concurrent.futures import ThreadPoolExecutor
warnings.filterwarnings('ignore')
D = '../../.moonshot-local/epoch_rv_kepler'
h = pd.read_csv('data/hosts_gaia.csv', dtype={'source_id': str})
k = pd.read_csv('data/koi.csv'); k2 = pd.read_csv('data/k2.csv'); k2 = k2[k2.default_flag == 1]
E = pd.concat([pd.DataFrame(dict(name=k.kepoi_name, disp=k.koi_disposition, P=k.koi_period, eP=k.koi_period_err1, T0=k.koi_time0bk + 2454833.0,
                                 eT0=k.koi_time0bk_err1, rp_re=k.koi_prad, mstar=k.koi_smass)),
               pd.DataFrame(dict(name=k2.pl_name, disp=k2.disposition, P=k2.pl_orbper, eP=k2.pl_orbpererr1, T0=k2.pl_tranmid,
                                 eT0=k2.pl_tranmiderr1, rp_re=k2.pl_rade, mstar=k2.st_mass))]).drop_duplicates('name')
E = E.merge(h[['name', 'source_id', 'rv_nb_transits', 'grvs_mag']], on='name', how='inner')

def read_zips(d):
    frames = []
    for fn in sorted(os.listdir(d)) if os.path.isdir(d) else []:
        try:
            with zipfile.ZipFile(f'{d}/{fn}') as z:
                frames += [pd.read_csv(io.BytesIO(z.read(n)), dtype={'source_id': str}) for n in z.namelist()]
        except Exception:
            pass
    return frames

if sys.argv[1] == 'fetch':
    os.makedirs(D, exist_ok=True)
    ids = list(dict.fromkeys(E[E.rv_nb_transits >= 6].sort_values('grvs_mag').source_id))
    batches = [(i, ids[i:i + 20]) for i in range(0, len(ids), 20)]
    def get(job):
        i, b = job; fn = f'{D}/k{i:05d}.zip'
        if os.path.exists(fn): return
        for attempt in range(3):
            try:
                r = requests.post('https://gea.esac.esa.int/data-server/data', data=dict(RETRIEVAL_TYPE='EPOCH_PARAMETERS_RVS_SINGLE', FORMAT='csv',
                                  RELEASE='Gaia DR4', ID=','.join('Gaia DR4 ' + x for x in b)), timeout=900)
                if r.status_code == 200 and r.content[:2] == b'PK':
                    open(fn, 'wb').write(r.content); print('batch', i, flush=True); return
                print(i, 'status', r.status_code, flush=True)
            except Exception as ex:
                print(i, 'err', ex, flush=True)
            time.sleep(20)
    print('sources', len(ids), 'batches', len(batches), flush=True)
    with ThreadPoolExecutor(2) as ex:
        list(ex.map(get, batches))

elif sys.argv[1] == 'fit':
    e = pd.concat(read_zips(D))
    ok = (e.rv_validity_flag.astype(str).str.lower() == 'true') & np.isfinite(e.radial_velocity) & np.isfinite(e.radial_velocity_error) \
         & (e.rv_outlier_condition.fillna(0) == 0) & (e.radial_velocity_error > 0)
    G = {s: g for s, g in e[ok].groupby('source_id')}
    rows = []
    for r in E.itertuples():
        g = G.get(r.source_id)
        if g is None or not (r.P > 0) or not np.isfinite(r.T0) or len(g) < 6: continue
        t = g.obs_time_rv.values + 2455197.5; v = g.radial_velocity.values; s = g.radial_velocity_error.values
        ph = 2 * np.pi * (t - r.T0) / r.P
        A = np.vstack([np.ones_like(t), np.sin(ph), np.cos(ph)]).T; W = 1 / s ** 2
        cov = np.linalg.inv(A.T @ (A * W[:, None])); c = cov @ (A.T @ (W * v))
        chi2 = np.sum(W * (v - A @ c) ** 2); dof = len(t) - 3; cov = cov * max(1.0, chi2 / dof)
        N = np.median(t - r.T0) / r.P
        eph = np.hypot(r.eT0 if np.isfinite(r.eT0) else 0, N * (r.eP if np.isfinite(r.eP) else 0)) / r.P
        rows.append(dict(name=r.name, gaia=r.source_id, disp=r.disp, P=r.P, n_rv=len(t), K_lock=-c[1], K_err=np.sqrt(cov[1, 1]),
                         K_sig=-c[1] / np.sqrt(cov[1, 1]), quad_sig=c[2] / np.sqrt(cov[2, 2]), chi2_red=chi2 / dof, ephem_phase_err=eph,
                         mstar=r.mstar, rp_re=r.rp_re))
    f = pd.DataFrame(rows); M1 = f.mstar.where(f.mstar > 0, 1.0)
    def m2_of(K):
        fm = 1.0361e-7 * np.clip(K, 0, None) ** 3 * f.P; m2 = np.cbrt(fm * M1 ** 2)
        for _ in range(30): m2 = np.cbrt(fm * (M1 + m2) ** 2)
        return m2 * 1047.6
    f['m2_mjup'] = m2_of(f.K_lock); f['m2_lo'] = m2_of(f.K_lock - f.K_err); f['m2_hi'] = m2_of(f.K_lock + f.K_err)
    f.to_csv('data/kepler_epoch_rv_fits.csv', index=False)
    sel = (f.K_sig > 5) & (f.quad_sig.abs() < 3)
    print('fitted', len(f), '| K>5s & |quad|<3', sel.sum(), '| m2 < 90', (sel & (f.m2_mjup < 90)).sum())
    pd.set_option('display.width', 220)
    print(f[sel].sort_values('m2_mjup')[['name', 'disp', 'P', 'n_rv', 'K_lock', 'K_err', 'quad_sig', 'chi2_red', 'ephem_phase_err', 'm2_mjup', 'rp_re']].round(3).to_string(index=False))
