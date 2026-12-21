"""Gaia DR4 epoch RVs, phase-locked at the transit ephemeris, for unpromoted community TOIs (CTOIs).
  python ctoi_rv.py ids    -> data/ctoi_gaia_rvs.csv   (TIC -> Gaia via MAST, then gaiadr4.all_source_rvs)
  python ctoi_rv.py fetch  -> ../../.moonshot-local/epoch_rv_ctoi/*.zip, then data/epoch_rv_ctoi.csv.gz
  python ctoi_rv.py fit    -> data/ctoi_epoch_rv_fits.csv (same model and selection as ../toi_orbits/fit_epoch_rv.py)
"""
import io, os, sys, time, zipfile, warnings
import numpy as np, pandas as pd, requests
from concurrent.futures import ThreadPoolExecutor
warnings.filterwarnings('ignore')
os.makedirs('data', exist_ok=True)
D = '../../.moonshot-local/epoch_rv_ctoi'
c = pd.read_csv('../gaia_transits/data/ctoi.txt', sep='|', dtype=str)
c = c[c['Promoted to TOI'].isna() | (c['Promoted to TOI'].str.strip() == '')]
num = lambda k: pd.to_numeric(c[k], errors='coerce')
C = pd.DataFrame(dict(ctoi=c['CTOI'], tic=c['TIC ID'], user_disp=c['User Disposition'], tfop=c['TFOPWG Disposition'], P=num('Period (days)'),
                      eP=num('Period (days) Error'), T0=num('Transit Epoch (BJD)'), eT0=num('Transit Epoch (BJD) err'),
                      depth=num('Depth ppm'), source=c['Discovery Data Source'], name=c['Candidate Name']))
cmd = sys.argv[1]

if cmd == 'ids':
    from astroquery.mast import Catalogs
    tics = sorted(set(C.tic.dropna()))
    out = []
    for i in range(0, len(tics), 500):
        r = Catalogs.query_criteria(catalog='Tic', ID=[int(x) for x in tics[i:i + 500]]).to_pandas()
        out.append(r[['ID', 'GAIA', 'Tmag', 'Teff', 'mass', 'rad']]); print('tic', i, flush=True)
    t = pd.concat(out).rename(columns={'ID': 'tic', 'GAIA': 'gaia'}); t['tic'] = t.tic.astype(str)
    t = t[t.gaia.notna() & (t.gaia.astype(str) != '')]; t['gaia'] = t.gaia.astype(str).str.split('.').str[0]
    cols = 'source_id, rv_nb_transits, rv_chisq_pvalue, rv_amplitude_robust, rv_renormalised_gof, grvs_mag'
    rows = []; ids = list(t.gaia)
    for i in range(0, len(ids), 900):
        q = f"SELECT {cols} FROM gaiadr4.all_source_rvs WHERE source_id IN ({','.join(ids[i:i + 900])})"
        r = requests.post('https://gea.esac.esa.int/tap-server/tap/sync', data=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=q), timeout=300)
        rows.append(pd.read_csv(io.StringIO(r.text), dtype={'source_id': str})); print('rvs', i, len(rows[-1]), flush=True)
    m = t.merge(pd.concat(rows), left_on='gaia', right_on='source_id', how='left')
    m.to_csv('data/ctoi_gaia_rvs.csv', index=False)
    print('CTOIs', len(C), '| TICs', len(tics), '| Gaia id', len(t), '| in all_source_rvs', m.source_id.notna().sum(), '| >= 6 RV transits', (m.rv_nb_transits >= 6).sum())

elif cmd == 'fetch':
    os.makedirs(D, exist_ok=True)
    m = pd.read_csv('data/ctoi_gaia_rvs.csv', dtype={'gaia': str, 'tic': str})
    have = set(pd.read_csv('../toi_orbits/data/epoch_rv.csv.gz', usecols=['source_id'], dtype={'source_id': str}).source_id)
    m = m[(m.rv_nb_transits >= 6) & ~m.gaia.isin(have)]
    ids = list(dict.fromkeys(m.sort_values('grvs_mag').gaia))
    batches = [(k, ids[k:k + 20]) for k in range(0, len(ids), 20)]
    def get(job):
        k, b = job; fn = f'{D}/c{k:05d}.zip'
        if os.path.exists(fn): return
        for attempt in range(3):
            try:
                r = requests.post('https://gea.esac.esa.int/data-server/data', data=dict(RETRIEVAL_TYPE='EPOCH_PARAMETERS_RVS_SINGLE', FORMAT='csv',
                                  RELEASE='Gaia DR4', ID=','.join('Gaia DR4 ' + i for i in b)), timeout=900)
                if r.status_code == 200 and r.content[:2] == b'PK':
                    open(fn, 'wb').write(r.content); print('batch', k, flush=True); return
                print(k, 'status', r.status_code, flush=True)
            except Exception as ex:
                print(k, 'err', ex, flush=True)
            time.sleep(20)
    print('new sources', len(ids), 'batches', len(batches), flush=True)
    with ThreadPoolExecutor(3) as ex:
        list(ex.map(get, batches))
    frames = []
    for fn in sorted(os.listdir(D)):
        try:
            with zipfile.ZipFile(f'{D}/{fn}') as z:
                frames += [pd.read_csv(io.BytesIO(z.read(n)), dtype={'source_id': str}) for n in z.namelist()]
        except Exception as ex:
            print('skip', fn, ex)
    e = pd.concat(frames); e.to_csv('data/epoch_rv_ctoi.csv.gz', index=False); print('sources', e.source_id.nunique(), 'epochs', len(e))

elif cmd == 'fit':
    ids = pd.read_csv('data/ctoi_gaia_rvs.csv', dtype={'tic': str, 'gaia': str})[['tic', 'gaia', 'mass']]
    C = C.merge(ids, on='tic', how='left')
    frames = [pd.read_csv('../toi_orbits/data/epoch_rv.csv.gz', dtype={'source_id': str}, low_memory=False)]
    if os.path.exists('data/epoch_rv_ctoi.csv.gz') and '--zips' not in sys.argv:
        frames.append(pd.read_csv('data/epoch_rv_ctoi.csv.gz', dtype={'source_id': str}, low_memory=False))
    else:  # interim: read the downloaded zips directly
        for fn in sorted(os.listdir(D)):
            try:
                with zipfile.ZipFile(f'{D}/{fn}') as z:
                    frames += [pd.read_csv(io.BytesIO(z.read(n)), dtype={'source_id': str}) for n in z.namelist()]
            except Exception:
                pass
    e = pd.concat(frames)
    ok = (e.rv_validity_flag.astype(str).str.lower() == 'true') & np.isfinite(e.radial_velocity) & np.isfinite(e.radial_velocity_error) \
         & (e.rv_outlier_condition.fillna(0) == 0) & (e.radial_velocity_error > 0)
    G = {k: g for k, g in e[ok].drop_duplicates(['source_id', 'obs_time_rv']).groupby('source_id')}
    rows = []
    for r in C.itertuples():
        g = G.get(r.gaia)
        if g is None or not (r.P > 0) or not np.isfinite(r.T0) or len(g) < 6: continue
        t = g.obs_time_rv.values + 2455197.5; v = g.radial_velocity.values; s = g.radial_velocity_error.values
        ph = 2 * np.pi * (t - r.T0) / r.P
        A = np.vstack([np.ones_like(t), np.sin(ph), np.cos(ph)]).T; W = 1 / s ** 2
        cov = np.linalg.inv(A.T @ (A * W[:, None])); cc = cov @ (A.T @ (W * v))
        chi2 = np.sum(W * (v - A @ cc) ** 2); dof = len(t) - 3; cov = cov * max(1.0, chi2 / dof)
        N = np.median(t - r.T0) / r.P
        eph = np.hypot(r.eT0 if np.isfinite(r.eT0) else 0, N * (r.eP if np.isfinite(r.eP) else 0)) / r.P
        rows.append(dict(ctoi=r.ctoi, tic=r.tic, gaia=r.gaia, user_disp=r.user_disp, tfop=r.tfop, source=r.source, name=r.name, P=r.P,
                         n_rv=len(t), K_lock=-cc[1], K_err=np.sqrt(cov[1, 1]), K_sig=-cc[1] / np.sqrt(cov[1, 1]), quad_sig=cc[2] / np.sqrt(cov[2, 2]),
                         chi2_red=chi2 / dof, ephem_phase_err=eph, mstar=r.mass, depth=r.depth))
    f = pd.DataFrame(rows); M1 = f.mstar.where(f.mstar > 0, 1.0)
    def m2_of(K):
        fm = 1.0361e-7 * np.clip(K, 0, None) ** 3 * f.P; m2 = np.cbrt(fm * M1 ** 2)
        for _ in range(30): m2 = np.cbrt(fm * (M1 + m2) ** 2)
        return m2 * 1047.6
    f['m2_mjup'] = m2_of(f.K_lock); f['m2_lo'] = m2_of(f.K_lock - f.K_err); f['m2_hi'] = m2_of(f.K_lock + f.K_err)
    f.to_csv('data/ctoi_epoch_rv_fits.csv', index=False)
    sel = (f.K_sig > 5) & (f.quad_sig.abs() < 3)
    print('CTOIs fitted', len(f), '| K>5s & |quad|<3', sel.sum(), '| of which m2 < 90 MJ', (sel & (f.m2_mjup < 90)).sum())
    pd.set_option('display.width', 220)
    print(f[sel & (f.m2_mjup < 90)][['ctoi', 'user_disp', 'tfop', 'source', 'P', 'n_rv', 'K_lock', 'K_err', 'quad_sig', 'chi2_red',
                                     'ephem_phase_err', 'm2_mjup']].round(3).sort_values('m2_mjup').to_string(index=False))
