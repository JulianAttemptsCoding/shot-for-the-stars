"""Fetch TESS light curves (SPOC 2-min preferred, else TESS-SPOC, else QLP; <= 6 sectors) for the RV-first targets,
store compact arrays in .moonshot-local/rvfirst_lc/<source_id>.npz and delete the FITS files. Threaded and resumable."""
import os, sys, shutil, warnings, numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
warnings.filterwarnings('ignore')
import lightkurve as lk
OUT = os.path.abspath('../../.moonshot-local/rvfirst_lc'); TMP = os.path.abspath('../../.moonshot-local/rvfirst_tmp'); os.makedirs(OUT, exist_ok=True)
T = pd.read_csv(sys.argv[1]); T = T.sort_values('phot_g_mean_mag')
def one(r):
    sid = int(r.source_id); fn = f'{OUT}/{sid}.npz'
    if os.path.exists(fn): return 'cached'
    d = f'{TMP}/{sid}'
    try:
        sr = lk.search_lightcurve(f'{r.ra} {r.dec}', radius=4)
        if len(sr) == 0: np.savez(fn, t=[], f=[], s=[], e=[]); return 'none'
        tab = sr.table; best = None
        for au in ('SPOC', 'TESS-SPOC', 'QLP'):
            idx = [i for i in range(len(tab)) if tab['author'][i] == au and (au != 'SPOC' or float(tab['exptime'][i]) == 120.0)]
            if idx: best = idx[:6]; break
        if best is None: np.savez(fn, t=[], f=[], s=[], e=[]); return 'none'
        tt, ff, ss, ee = [], [], [], []
        for i in best:
            lc = sr[i].download(quality_bitmask='hard', download_dir=d)
            col = 'pdcsap_flux' if 'pdcsap_flux' in lc.colnames and np.isfinite(lc.pdcsap_flux.value).sum() > 100 else 'flux'
            t = np.asarray(lc.time.value, float); f = np.asarray(lc[col].value, float); ok = np.isfinite(t) & np.isfinite(f) & (f > 0)
            tt.append(t[ok]); ff.append((f[ok] / np.nanmedian(f[ok])).astype(np.float32)); ss.append(np.full(ok.sum(), int(str(tab['mission'][i]).split()[-1]), np.int16)); ee.append(np.full(ok.sum(), float(tab['exptime'][i]), np.float32))
        np.savez(fn, t=np.concatenate(tt), f=np.concatenate(ff), s=np.concatenate(ss), e=np.concatenate(ee)); return f'ok {len(best)}'
    except Exception as ex:
        return f'fail {str(ex)[:60]}'
    finally:
        shutil.rmtree(d, ignore_errors=True)
with ThreadPoolExecutor(6) as ex:
    for k, (r, res) in enumerate(zip(T.itertuples(), ex.map(one, T.itertuples()))):
        if k % 25 == 0: print(k, r.source_id, res, flush=True)
print('done', flush=True)
