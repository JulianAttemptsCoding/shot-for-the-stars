"""Fast TESS light-curve fetch without the MAST portal search: TIC IDs by Gaia ID (one batched TIC query), sectors
from tess-point, then direct HTTPS downloads of QLP and TESS-SPOC HLSP files (8 threads).
Saves <cache>/<gaia_id>.npy = [time (BTJD), flux flattened with a 0.5-d biweight], the format tess_confirm.py reads.
usage: tess_direct.py ids.txt|id1,id2,... cache_dir [--max-sectors 3] [--ticmap file.csv]"""
import os, io, sys, warnings, requests, numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
from wotan import flatten
warnings.filterwarnings('ignore')
arg = sys.argv[1]; ids = [int(x) for x in (open(arg).read() if os.path.exists(arg) else arg).replace('\n', ',').split(',') if x.strip()]
cache = sys.argv[2]; os.makedirs(cache, exist_ok=True)
maxsec = int(sys.argv[sys.argv.index('--max-sectors') + 1]) if '--max-sectors' in sys.argv else 3
ticmap = sys.argv[sys.argv.index('--ticmap') + 1] if '--ticmap' in sys.argv else os.path.join(cache, 'ticmap.csv')
todo = [i for i in ids if not os.path.exists(f'{cache}/{i}.npy')]
M = pd.read_csv(ticmap) if os.path.exists(ticmap) else pd.DataFrame(columns=['gaia', 'tic', 'ra', 'dec'])
need = [i for i in todo if i not in set(M.gaia)]
if need:
    from astroquery.mast import Catalogs
    for k in range(0, len(need), 300):
        r = Catalogs.query_criteria(catalog='Tic', GAIA=[str(i) for i in need[k:k + 300]]).to_pandas()
        r = r[r.GAIA.notna()]
        M = pd.concat([M, pd.DataFrame(dict(gaia=r.GAIA.astype('int64'), tic=r.ID.astype('int64'), ra=r.ra, dec=r.dec))], ignore_index=True)
        M.drop_duplicates('gaia').to_csv(ticmap, index=False); print('TIC map', len(M), flush=True)
M = M.drop_duplicates('gaia').set_index('gaia')
from tess_stars2px import tess_stars2px_function_entry as t2p
S = requests.Session()
def urls(tic, sec):
    t = f'{tic:016d}'; p = f'{t[:4]}/{t[4:8]}/{t[8:12]}/{t[12:]}'
    return [f'https://archive.stsci.edu/hlsps/tess-spoc/s{sec:04d}/target/{p}/hlsp_tess-spoc_tess_phot_{t}-s{sec:04d}_tess_v1_lc.fits',
            f'https://archive.stsci.edu/hlsps/qlp/s{sec:04d}/{p}/hlsp_qlp_tess_ffi_s{sec:04d}-{t}_tess_v01_llc.fits']
def one(gid):
    if gid not in M.index: return gid, 'no TIC'
    m = M.loc[gid]; tic = int(m.tic)
    out = t2p(np.array([tic]), np.array([m.ra]), np.array([m.dec])); secs = sorted(set(int(s) for s in out[3] if s <= 100), reverse=True)
    T, F, got = [], [], []
    for sec in secs:
        for u in urls(tic, sec):
            try:
                r = S.get(u, timeout=60)
                if r.status_code != 200: continue
                with fits.open(io.BytesIO(r.content)) as h:
                    d = h[1].data; cols = d.columns.names
                    col = next(c for c in ('PDCSAP_FLUX', 'KSPSAP_FLUX', 'SAP_FLUX') if c in cols)
                    t = np.asarray(d['TIME'], float); f = np.asarray(d[col], float); q = np.asarray(d['QUALITY']) if 'QUALITY' in cols else np.zeros(len(t))
                ok = np.isfinite(t) & np.isfinite(f) & (q == 0) & (f > 0)
                if ok.sum() < 200: continue
                T.append(t[ok]); F.append(flatten(t[ok], f[ok] / np.nanmedian(f[ok]), method='biweight', window_length=0.5)); got.append(sec); break
            except Exception: continue
        if len(got) >= maxsec: break
    np.save(f'{cache}/{gid}.npy', np.vstack([np.concatenate(T), np.concatenate(F)]) if T else np.zeros((2, 0)))
    return gid, f'sectors {got}'
with ThreadPoolExecutor(8) as ex:
    for k, (g, res) in enumerate(ex.map(one, todo)):
        if k % 20 == 0: print(k, g, res, flush=True)
print('done', len(todo), flush=True)
