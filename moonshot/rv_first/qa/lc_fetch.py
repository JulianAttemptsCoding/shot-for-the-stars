"""Download TESS-SPOC (full-frame) light curves and keep raw SAP and PDCSAP flux in 30-min bins, one .npz per star and sector.
Time is TJD (BJD - 2457000). QUALITY == 0 only. No detrending of any kind.
usage: python lc_fetch.py match.csv(source_id,tic,sector) cache_dir [--budget seconds] [--threads n]"""
import sys, os, io, time, requests, numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
M = pd.read_csv(sys.argv[1]); C = sys.argv[2]; os.makedirs(C, exist_ok=True)
opt = lambda k, d: type(d)(sys.argv[sys.argv.index(k) + 1]) if k in sys.argv else d
BUD, NT = opt('--budget', 560.0), opt('--threads', 4); t0 = time.time(); S = requests.Session()
def one(r):
    fn = f'{C}/{r.source_id}_{r.sector}.npz'
    if os.path.exists(fn): return 'cached'
    if time.time() - t0 > BUD: return 'late'
    z = f'{int(r.tic):016d}'; u = f'https://archive.stsci.edu/hlsps/tess-spoc/s{r.sector:04d}/target/{z[:4]}/{z[4:8]}/{z[8:12]}/{z[12:]}/hlsp_tess-spoc_tess_phot_{z}-s{r.sector:04d}_tess_v1_lc.fits'
    for k in range(3):
        try:
            x = S.get(u, timeout=60)
            if x.status_code == 404: return 'missing'
            if x.status_code != 200: time.sleep(3); continue
            with fits.open(io.BytesIO(x.content)) as h:
                d = h[1].data; H = h[1].header; H0 = h[0].header
                t = np.asarray(d['TIME'], float); s = np.asarray(d['SAP_FLUX'], float); p = np.asarray(d['PDCSAP_FLUX'], float); q = np.asarray(d['QUALITY'])
                meta = np.array([H.get('CROWDSAP') or np.nan, H.get('FLFRCSAP') or np.nan, H0.get('TESSMAG') or np.nan, float(r.tic), np.nanmedian(np.diff(t[np.isfinite(t)])) * 1440], float)
            ok = np.isfinite(t) & np.isfinite(s) & (q == 0) & (s > 0)
            if ok.sum() < 100: np.savez(fn, b=np.zeros((0, 4), 'f4'), t=np.zeros(0), meta=meta); return 'short'
            t, s, p = t[ok], s[ok], p[ok]; sm = np.nanmedian(s); pm = np.nanmedian(p); k_ = np.floor(t * 48).astype(np.int64); _, i = np.unique(k_, return_inverse=True)
            n = np.bincount(i); fp = np.isfinite(p); npd = np.bincount(i, fp)
            tb = np.bincount(i, t) / n; sb = np.bincount(i, s / sm) / n; pb = np.where(npd > 0, np.bincount(i, np.where(fp, p / pm, 0)) / np.maximum(npd, 1), np.nan)
            np.savez(fn, t=tb, b=np.c_[sb, pb, n, npd].astype('f4'), meta=meta); return 'ok'
        except Exception as ex: err = str(ex)[:80]; time.sleep(2)
    return 'fail'
with ThreadPoolExecutor(NT) as ex: R = list(ex.map(one, M.itertuples()))
print(pd.Series(R).value_counts().to_dict(), f'{time.time() - t0:.0f} s')
