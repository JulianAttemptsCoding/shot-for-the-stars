"""Direction control: Gaia DR4 epoch RVs of companions KNOWN to transit, folded on their published transit times (light curves made by other teams).
At a transit the companion is in front, so with the convention of rv_kepler.py the fitted signed K must be POSITIVE when the front conjunction is put at the transit time.
Same code (rv_kepler.rv) and same data product as for the three systems. Published e, w are used where the archive lists them. No fit to the phase: only gamma and signed K are free.
usage: python rv_sign_test.py <dir with zips, nasa.csv, toi_bd.csv>  -> rv_sign_test.csv"""
import sys, io, glob, zipfile, numpy as np, pandas as pd
from rv_kepler import rv
D = sys.argv[1]; F = []
for z in sorted(glob.glob(D + '/s*.zip')):
    with zipfile.ZipFile(z) as f: F += [pd.read_csv(io.BytesIO(f.read(n)), dtype={'source_id': str}) for n in f.namelist()]
E = pd.concat(F); E = E[(E.rv_validity_flag.astype(str).str.lower() == 'true') & (E.radial_velocity_error > 0) & np.isfinite(E.radial_velocity)]
n = pd.read_csv(D + '/nasa.csv'); n['id'] = n.gaia_dr3_id.str.split().str[-1]
L = [dict(name=r.pl_name, id=r.id, P=r.pl_orbper, eP=r.pl_orbpererr1, T0=r.pl_tranmid, eT0=r.pl_tranmiderr1, e=r.pl_orbeccen, w=r.pl_orblper, Kpub=r.pl_rvamp / 1000, src='NASA archive') for r in n.itertuples()]
t = pd.read_csv(D + '/toi_bd.csv', dtype={'id': str, 'TOI': str}); have = {x['id'] for x in L}
L += [dict(name='TOI-' + a, id=i, P=p, eP=0, T0=T, eT0=0, e=np.nan, w=np.nan, Kpub=np.nan, src='TOI table') for a, i, p, T in zip(t.TOI, t.id, t['Period (days)'], t['Epoch (BJD)']) if i not in have]
out = []
for x in L:
    g = E[E.source_id == x['id']]
    if len(g) < 8 or not np.isfinite(x['T0']): continue
    tt = g.obs_time_rv.values + 2455197.5; v = g.radial_velocity.values; s = g.radial_velocity_error.values
    ok = np.isfinite(x['e']) and np.isfinite(x['w']); e = x['e'] if ok else 0.; w = np.radians(x['w']) if ok else 0.
    b = rv(tt, 0., 1., e, w, x['T0'], x['P'], which=+1)[0]; A = np.c_[np.ones_like(tt), b] / s[:, None]; C = np.linalg.inv(A.T @ A); c = C @ (A.T @ (v / s)); chi = np.sum((v / s - A @ c) ** 2) / (len(tt) - 2)
    ek = np.sqrt(C[1, 1] * max(1, chi)); ncyc = abs(tt.mean() - x['T0']) / x['P']; out.append(dict(x, n=len(tt), K_signed=c[1], eK=ek, sig=c[1] / ek, chi2r=chi, eph_phase_err=np.hypot(x['eT0'] if x['eT0'] == x['eT0'] else 0, ncyc * (x['eP'] if x['eP'] == x['eP'] else 0)) / x['P']))
o = pd.DataFrame(out).sort_values('sig', ascending=False); o.drop(columns=['id']).to_csv('rv_sign_test.csv', index=False); pd.set_option('display.width', 220)
print(o[['name', 'P', 'e', 'Kpub', 'n', 'K_signed', 'eK', 'sig', 'chi2r', 'eph_phase_err', 'src']].round(4).to_string(index=False))
d = o[o.sig.abs() > 4]; print(f'\ndetected at > 4 sigma: {len(d)}; companion in front at the published transit (K > 0): {(d.sig > 0).sum()}; behind (K < 0): {(d.sig < 0).sum()}')
p = d[np.isfinite(d.Kpub)]; print(f'with a published K: {len(p)}, median signed K_Gaia / K_published = {np.median(p.K_signed / p.Kpub):.3f}, all: {np.round((p.K_signed / p.Kpub).values, 2)}')
