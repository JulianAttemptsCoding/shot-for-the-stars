"""Difference-image centroid test on cached TESScut cutouts.

Usage: python diff_image.py <source_id> --P P --T0 T0(BTJD) --dur D(days)
For each cached 13x13 cutout sector: per transit, image(in transit, |dt|<D/3) minus image(out of
transit, D < |dt| < D+0.3 d). The flux-weighted centroid of the mean difference image (3x3 box
about its peak) is compared with the target pixel position and nearby Gaia DR4 stars.
Uncertainty: jackknife over transits. Prints offsets in arcsec (21 arcsec per pixel) and writes
plots/diff_<source_id>_s<sector>.png.
"""
import argparse, glob, os, warnings
import numpy as np, pandas as pd
warnings.filterwarnings('ignore')
import lightkurve as lk
from astropy.coordinates import SkyCoord
import astropy.units as u

CACHE = os.path.abspath('../../.moonshot-local/tesscut/tesscut')


def centroid(img, x0, y0):
    iy, ix = np.unravel_index(np.nanargmax(np.where(np.hypot(*np.meshgrid(np.arange(img.shape[1]) - x0, np.arange(img.shape[0]) - y0)) < 3, img, -np.inf)), img.shape)
    ys, xs = slice(max(iy - 1, 0), iy + 2), slice(max(ix - 1, 0), ix + 2)
    sub = np.clip(img[ys, xs], 0, None)
    yy, xx = np.mgrid[ys, xs]
    return (sub * xx).sum() / sub.sum(), (sub * yy).sum() / sub.sum()


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('sid'); ap.add_argument('--P', type=float, required=True)
    ap.add_argument('--T0', type=float, required=True); ap.add_argument('--dur', type=float, required=True)
    a = ap.parse_args()
    g = pd.read_csv('data/xmatch.csv', dtype={'source_id': str}).set_index('source_id'); c = g.loc[a.sid]
    coord = SkyCoord(c.ra * u.deg, c.dec * u.deg)
    files = sorted(glob.glob(os.path.join(CACHE, f'tess-s*_{c.ra:.6f}_{c.dec:.6f}_13x13_astrocut.fits')))
    for fn in files:
        tpf = lk.read(fn); sec = int(os.path.basename(fn)[6:10])
        F = np.asarray(tpf.flux.value, float); t = np.asarray(tpf.time.value, float)
        ok = (tpf.quality == 0) & np.isfinite(F).all(axis=(1, 2)) & (np.nanmedian(F.reshape(len(F), -1), axis=1) > 0)
        F, t = F[ok], t[ok]
        x0, y0 = tpf.wcs.world_to_pixel(coord)
        yy, xx = np.mgrid[:F.shape[1], :F.shape[2]]
        med0 = np.nanmedian(F, axis=0); far = np.hypot(xx - x0, yy - y0) > 4
        bmask = far & (med0 < np.nanpercentile(med0[far], 60))
        F = F - np.nanmedian(F[:, bmask], axis=1)[:, None, None]  # per-frame background
        n = np.round((t - a.T0) / a.P); dt = t - a.T0 - n * a.P
        diffs = []
        for k in np.unique(n[np.abs(dt) < a.dur / 3]):
            m = n == k
            inn = m & (np.abs(dt) < a.dur / 3); out = m & (np.abs(dt) > a.dur) & (np.abs(dt) < a.dur + 0.3)
            if inn.sum() >= 3 and out.sum() >= 10:
                diffs.append(np.median(F[out], axis=0) - np.median(F[inn], axis=0))
        if len(diffs) < 2:
            print(sec, 'too few transits'); continue
        diffs = np.array(diffs); D = diffs.mean(axis=0)
        cx, cy = centroid(D, x0, y0)
        jk = np.array([centroid(np.delete(diffs, i, axis=0).mean(axis=0), x0, y0) for i in range(len(diffs))])
        nj = len(diffs); err = np.sqrt((nj - 1) / nj * ((jk - jk.mean(axis=0)) ** 2).sum(axis=0))
        # out-of-transit (direct image) centroid as a reference for systematic offsets
        oot = np.median(F[np.abs(dt) > a.dur], axis=0)
        ox, oy = centroid(oot, x0, y0)
        off = np.hypot(cx - x0, cy - y0) * 21; offo = np.hypot(cx - ox, cy - oy) * 21
        sig = off / (np.hypot(*err) * 21 + 1e-9)
        print(f'sector {sec}: transits {nj}  target px ({x0:.2f},{y0:.2f})  diff centroid ({cx:.2f},{cy:.2f}) +- ({err[0]:.2f},{err[1]:.2f}) px'
              f'  offset vs Gaia position {off:.1f}" ({sig:.1f} sig)  vs OOT centroid {offo:.1f}"  depth in peak px {D.max()/np.median(oot[np.unravel_index(np.argmax(D), D.shape)])*1e3:.1f} ppt')
        import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(8, 4))
        ax[0].imshow(oot, origin='lower'); ax[0].set_title(f'S{sec} out-of-transit', fontsize=8)
        ax[1].imshow(D, origin='lower'); ax[1].set_title('out - in (difference)', fontsize=8)
        for axx in ax:
            axx.plot(x0, y0, 'r+', ms=12, label='target (Gaia)'); axx.plot(cx, cy, 'wx', ms=10, label='diff centroid')
        ax[1].legend(fontsize=7)
        fig.tight_layout(); fig.savefig(f'plots/diff_{a.sid}_s{sec}.png', dpi=80); plt.close(fig)


if __name__ == '__main__':
    main()
