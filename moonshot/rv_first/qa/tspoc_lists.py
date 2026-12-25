"""Which of our SB1 dwarfs have TESS-SPOC light curves? Downloads every per-sector TESS-SPOC target list (8 MB each), matches by
position (4") against a list of stars, and keeps only the matches. usage: python tspoc_lists.py stars.csv(source_id,ra,dec) out.csv"""
import sys, io, os, requests, numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
from scipy.spatial import cKDTree
S = pd.read_csv(sys.argv[1]).drop_duplicates('source_id').reset_index(drop=True); OUT = sys.argv[2]
def xyz(ra, dec):
    r, d = np.radians(np.asarray(ra, float)), np.radians(np.asarray(dec, float)); return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]
T = cKDTree(xyz(S.ra, S.dec)); U = 'https://archive.stsci.edu/hlsps/tess-spoc/target_lists/s%04d.csv'
def one(s):
    for k in range(4):
        try:
            r = requests.get(U % s, timeout=180)
            if r.status_code == 404: return s, None
            d = pd.read_csv(io.BytesIO(r.content)); d.columns = ['tic', 'ra', 'dec']; break
        except Exception as ex: err = ex
    else: print(s, 'failed', err, flush=True); return s, None
    dd, i = T.query(xyz(d.ra, d.dec), distance_upper_bound=np.radians(4 / 3600)); ok = np.isfinite(dd)
    return s, pd.DataFrame(dict(source_id=S.source_id.values[i[ok]], tic=d.tic.values[ok], sector=s, sep=np.degrees(dd[ok]) * 3600))
out = []
with ThreadPoolExecutor(4) as ex:
    for s, d in ex.map(one, range(1, 100)):
        if d is not None: out.append(d); print(s, len(d), flush=True)
o = pd.concat(out).sort_values(['source_id', 'sector', 'sep']).drop_duplicates(['source_id', 'sector']); o.to_csv(OUT, index=False)
print('stars with TESS-SPOC data', o.source_id.nunique(), 'of', len(S), '| light curves', len(o))
