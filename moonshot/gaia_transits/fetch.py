"""Download TESS light curves for Gaia DR4 transit candidates (lightkurve / MAST).

Usage: python fetch.py [--controls N] [--workers W]
Writes lc/<source_id>.npz with time (BTJD), flux, flux_err, sector, plus the TIC, author and
distance of the matched light curve. Preference: SPOC 120 s > TESS-SPOC > QLP; at most 10 sectors.
Positive controls: N known TOIs whose TOI period matches the Gaia period (ratio 1 within 1%).
"""
import argparse, os, sys, json, warnings
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
import lightkurve as lk
from astropy.coordinates import SkyCoord
import astropy.units as u

ap = argparse.ArgumentParser()
ap.add_argument('--controls', type=int, default=30)
ap.add_argument('--workers', type=int, default=8)
ap.add_argument('--only', default='')
a = ap.parse_args()
os.makedirs('lc', exist_ok=True)
CACHE = os.path.abspath('../../.moonshot-local/lkcache')
g = pd.read_csv('data/xmatch.csv', dtype={'source_id': str})
todo = g[~g.known]
ctl = g[g.toi.notna() & ((g.toi_period / g.transit_period - 1).abs() < 0.01)].sample(a.controls, random_state=1) if a.controls else g.iloc[:0]
todo = pd.concat([todo.assign(role='target'), ctl.assign(role='control')])
if a.only:
    todo = todo[todo.source_id.isin(a.only.split(','))]
else:
    todo[['source_id', 'role']].to_csv('data/fetch_roles.csv', index=False)
PRI = {'SPOC': 0, 'TESS-SPOC': 1, 'QLP': 2}

def one(row):
    out = f'lc/{row.source_id}.npz'
    if os.path.exists(out):
        return row.source_id, 'cached'
    c = SkyCoord(row.ra * u.deg, row.dec * u.deg)
    try:
        sr = lk.search_lightcurve(c, radius=6 * u.arcsec, mission='TESS')
    except Exception as e:
        return row.source_id, f'search-error {e}'[:120]
    if len(sr) == 0:
        np.savez(out, none=1)
        return row.source_id, 'none'
    t = sr.table.to_pandas()
    t['pri'] = t.author.map(PRI).fillna(9)
    t = t[t.pri < 9]
    if 'exptime' in t:
        t = t[(t.author != 'SPOC') | (t.exptime.astype(float) == 120)]
    if len(t) == 0:
        np.savez(out, none=1)
        return row.source_id, 'none-usable'
    # nearest target name, best author
    t = t.sort_values(['distance', 'pri'])
    tic = t.target_name.iloc[0]
    t = t[t.target_name == tic]
    best = t.pri.min()
    t = t[t.pri == best].drop_duplicates('mission').head(10)
    T, F, E, S = [], [], [], []
    for i in t.index:
        try:
            lc = sr[int(i)].download(download_dir=CACHE, quality_bitmask='default')
            lc = lc.remove_nans().normalize()
            T.append(np.asarray(lc.time.value, float)); F.append(np.asarray(lc.flux.value, float))
            E.append(np.asarray(lc.flux_err.value, float)); S.append(np.full(len(lc), int(lc.meta.get('SECTOR', -1))))
        except Exception as e:
            continue
    if not T:
        np.savez(out, none=1)
        return row.source_id, 'download-failed'
    np.savez_compressed(out, time=np.concatenate(T), flux=np.concatenate(F), flux_err=np.concatenate(E),
                        sector=np.concatenate(S), tic=str(tic), author=t.author.iloc[0],
                        dist=float(t.distance.iloc[0]))
    return row.source_id, f'ok {t.author.iloc[0]} {len(T)} sectors'

with ThreadPoolExecutor(a.workers) as ex:
    futs = [ex.submit(one, r) for r in todo.itertuples()]
    for i, f in enumerate(as_completed(futs)):
        try:
            sid, msg = f.result()
        except Exception as ex:
            sid, msg = '?', f'error {ex}'[:120]
        with open('fetch_progress.log', 'a') as fh:
            fh.write(f'{i} {sid} {msg}\n')
