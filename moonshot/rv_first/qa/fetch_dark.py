"""TESS-band linear limb darkening u and gravity darkening y (Claret 2017, A&A 600, A30, tables 24 and 29; solar metallicity) from the
CfA VizieR mirror -> claret2017_tess.csv, with the ellipsoidal coefficient alpha = 0.15 (15 + u)(1 + y)/(3 - u) (Morris & Naftilan 1993)."""
import os, io, requests, numpy as np, pandas as pd
U = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A%2BA/600/A30/'
def get(q):
    L = [l for l in requests.get(U + q, timeout=60).text.splitlines() if l and not l.startswith('#')]; return pd.DataFrame([l.split('\t') for l in L[3:]], columns=[c.strip() for c in L[0].split('\t')]).apply(pd.to_numeric, errors='coerce')
u = get('table24&-out.max=3000&Z=0.0&xi=2.0&Teff=3500..8500&logg=4.0..4.5&-out=logg,Teff,uLSM')
y = get('table29&-out.max=3000&Z=0.0&logg=4.0..4.5&-out=xi,logg,logTeff,y'); y = y[(y.logTeff < 3.93)]; print(len(u), len(y), y.xi.unique())
y = y[y.xi == y.xi.unique()[np.argmin(abs(y.xi.unique() - 2))]]; T = np.arange(3750, 8001, 125); out = pd.DataFrame(dict(Teff=T))
f = lambda d, x, v: np.mean([np.interp(T, *(lambda e: (e[x], e[v]))(d[d.logg == g].sort_values(x).groupby(x, as_index=False)[v].mean())) for g in (4.0, 4.5)], axis=0)
y = y.assign(Teff=10 ** y.logTeff); out['u'] = f(u, 'Teff', 'uLSM'); out['y'] = f(y, 'Teff', 'y'); out['alpha'] = 0.15 * (15 + out.u) * (1 + out.y) / (3 - out.u)
out.round(4).to_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'claret2017_tess.csv'), index=False); print(out.iloc[::4].round(3).to_string())
