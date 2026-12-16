"""Scan motion at fixed sky centres and parallax, repeating the scan on shuffled radii."""
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.stats import hypergeom
from priority_check import CACHE, FIELDS, sky, save


def scan(label, faint, seed, trials=4999, matched=False):
    ra, dec, x, y, pl = FIELDS[label]
    d = pd.read_csv(CACHE/f'priority_{label}.csv')
    radius = sky(ra,dec).separation(sky(d.ra,d.dec)).arcmin
    keep = ((radius < 24) & (d.phot_g_mean_mag >= 12) &
            ((d.phot_g_mean_mag >= 18.5) == faint) &
            (abs(d.parallax-d.tentative_parallax_bias-pl) < np.hypot(.06,2*d.parallax_error)))
    d = d[keep]
    r = radius[keep]
    # Absolute grid fully contained in the query even for the widest motion circle.
    a, b, width = np.meshgrid(np.arange(-60,1)/20, np.arange(-40,1)/20, [.10,.16,.25])
    valid = (abs(a-x)+width <= .650001) & (abs(b-y)+width <= .650001)
    a, b, width = a[valid], b[valid], width[valid]
    mask = np.hypot(d.pmra.values-a[:,None], d.pmdec.values-b[:,None]) < width[:,None]
    total = mask.sum(axis=1)
    matrix = csr_matrix(mask.astype(np.int32))
    rng = np.random.default_rng(seed)
    # Column zero is observed. Shuffle within G bins, keeping positions and each
    # star's parallax and motion together as separate blocks.
    perm = np.empty((len(d),trials+1), dtype=np.float32)
    perm[:,0] = r
    bins = [np.floor(d.phot_g_mean_mag)]
    if matched:
        bins.extend([np.floor(d.bp_rp.fillna(-99)*3), np.floor(np.log2(d.parallax_error))])
    for idx in d.groupby(bins, dropna=False).indices.values():
        perm[idx,1:] = rng.permuted(np.broadcast_to(r[idx,None],(len(idx),trials)), axis=0)
    best = np.ones(trials+1)
    for aperture in [6,8,10]:
        n = sum(r < aperture)
        counts = matrix @ (perm < aperture).astype(np.int32)
        assert np.array_equal(counts[:,0], mask[:,r<aperture].sum(axis=1))
        # Hypergeometric tails only rank windows. The permutations calibrate the minimum.
        tails = hypergeom.sf(np.arange(counts.max()+1)[None,:]-1,
                             len(d), np.arange(total.max()+1)[:,None], n)
        scores = tails[total[:,None],counts]
        if scores[:,0].min() < best[0]:
            j = scores[:,0].argmin()
            result = dict(field=label, faint=int(faint), radius=aperture, pmra=a[j], pmdec=b[j],
                          offset=np.hypot(a[j]-x,b[j]-y), tolerance=width[j],
                          inside=counts[j,0], expected=n*total[j]/len(d), grid=len(a)*3)
        best = np.minimum(best,scores.min(axis=0))
    hits = int(sum(best[1:]<=best[0]))
    return dict(**result, trials=trials, hits=hits, local_p=(hits+1)/(trials+1))


if __name__ == '__main__':
    results = [scan(label, faint, 91779+2*i+faint)
               for i,label in enumerate(FIELDS) for faint in [False,True]]
    results.extend(scan('west', faint, 91800+faint, matched=True) for faint in [False, True])
    for j, row in enumerate(results):
        row['strata'] = 'magnitude_color_error' if j>=6 else 'magnitude'
    print(save(results,'scan').round(5).to_string(index=False))
