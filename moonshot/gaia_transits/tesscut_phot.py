"""Simple aperture photometry from TESS FFI cutouts (MAST TESScut) for chosen Gaia candidates.

Usage: python tesscut_phot.py <source_id>[,<source_id>...] [--sectors 57,77] [--merge]
For each sector: 13x13 cutout, circular aperture (radius 1.0/1.5/2.0 px, chosen by lowest
1-hour scatter after a running-median detrend), background = per-cadence median of faint pixels
beyond 4 px. Writes lc_cut/<sid>.npz in the fetch.py format (author='TESSCUT').
--merge also writes lc_merged/<sid>.npz = HLSP light curve (lc/) + cutout sectors not already in it.
"""
import argparse, os, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
import lightkurve as lk
from astroquery.mast import Tesscut
from astropy.coordinates import SkyCoord
import astropy.units as u

CACHE = os.path.abspath('../../.moonshot-local/tesscut')


def rstd(x):
    return 1.4826 * np.nanmedian(np.abs(x - np.nanmedian(x)))


def scatter_1h(t, f):
    from scipy.ndimage import median_filter
    tr = median_filter(f, size=max(3, int(0.5 / np.median(np.diff(t)))), mode='nearest')
    r = f / tr
    k = np.floor((t - t[0]) / (1 / 24)).astype(int)
    n = np.bincount(k); w = n > 0
    return rstd(np.bincount(k, r)[w] / n[w])


def photometry(tpf, coord):
    x0, y0 = tpf.wcs.world_to_pixel(coord)
    ny, nx = tpf.flux.shape[1:]
    yy, xx = np.mgrid[:ny, :nx]
    r = np.hypot(xx - x0, yy - y0)
    F = np.asarray(tpf.flux.value, float)
    ok = (tpf.quality == 0) & np.isfinite(F).all(axis=(1, 2))
    ok &= np.nanmedian(F.reshape(len(F), -1), axis=1) > 0  # drop empty (zero-filled) frames
    F, t = F[ok], np.asarray(tpf.time.value, float)[ok]
    med = np.nanmedian(F, axis=0)
    bmask = (r > 4) & (med < np.nanpercentile(med[r > 4], 60))
    bkg = np.nanmedian(F[:, bmask], axis=1)
    best = None
    for rad in (1.0, 1.5, 2.0):
        ap = r <= rad
        f = F[:, ap].sum(axis=1) - ap.sum() * bkg
        g = np.isfinite(f) & (f > 0)
        if g.sum() < 100:
            continue
        s = scatter_1h(t[g], f[g] / np.nanmedian(f[g]))
        if best is None or s < best[0]:
            best = (s, rad, t[g], f[g] / np.nanmedian(f[g]))
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('ids')
    ap.add_argument('--sectors', default='')
    ap.add_argument('--merge', action='store_true')
    a = ap.parse_args()
    g = pd.read_csv('data/xmatch.csv', dtype={'source_id': str}).set_index('source_id')
    os.makedirs('lc_cut', exist_ok=True); os.makedirs('lc_merged', exist_ok=True)
    for sid in a.ids.split(','):
        c = g.loc[sid]; coord = SkyCoord(c.ra * u.deg, c.dec * u.deg)
        sectors = [int(s) for s in a.sectors.split(',')] if a.sectors else list(Tesscut.get_sectors(coordinates=coord)['sector'])
        T, F, S, info = [], [], [], []
        for s in sectors:
            try:
                import glob
                hit = glob.glob(os.path.join(CACHE, 'tesscut', f'tess-s{s:04d}-*_{c.ra:.6f}_{c.dec:.6f}_13x13_astrocut.fits'))
                tpf = lk.read(hit[0]) if hit else lk.search_tesscut(coord, sector=s)[0].download(cutout_size=13, download_dir=CACHE)
                res = photometry(tpf, coord)
            except Exception as e:
                print(sid, s, 'failed', str(e)[:80]); continue
            if res is None:
                continue
            sc, rad, t, f = res
            T.append(t); F.append(f); S.append(np.full(len(t), s)); info.append((s, rad, round(sc * 1e3, 2)))
        if not T:
            print(sid, 'no cutout photometry'); continue
        t, f, s = np.concatenate(T), np.concatenate(F), np.concatenate(S)
        e = np.full(len(f), rstd(np.diff(f)) / np.sqrt(2))
        np.savez_compressed(f'lc_cut/{sid}.npz', time=t, flux=f, flux_err=e, sector=s, tic='', author='TESSCUT', dist=0.0)
        print(sid, 'sector, aperture radius px, 1-h scatter ppt:', info)
        if a.merge and os.path.exists(f'lc/{sid}.npz'):
            d = np.load(f'lc/{sid}.npz', allow_pickle=True)
            if 'none' not in d:
                have = set(np.unique(d['sector']).tolist())
                keep = ~np.isin(s, list(have))
                np.savez_compressed(f'lc_merged/{sid}.npz', time=np.r_[d['time'], t[keep]], flux=np.r_[d['flux'], f[keep]],
                                    flux_err=np.r_[d['flux_err'], e[keep]], sector=np.r_[d['sector'], s[keep]],
                                    tic=str(d['tic']), author=str(d['author']) + '+TESSCUT', dist=float(d['dist']))
                print(sid, 'merged: HLSP sectors', sorted(have), '+ cutout', sorted(set(s[keep].tolist())))


if __name__ == '__main__':
    main()
