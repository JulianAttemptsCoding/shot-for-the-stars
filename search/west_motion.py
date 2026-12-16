"""Radial-velocity-free comparison of three Gaia endpoint samples."""
from pathlib import Path
from itertools import combinations

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord

ROOT = Path(__file__).resolve().parent
COLUMNS = ['ra', 'dec', 'pmra', 'pmdec', 'pl']
K = 4.74047046  # km/s per mas/yr at one kpc
# Columns are the three ICRS axes expressed in Galactic coordinates.
GAL = SkyCoord([0, 90, 0], [0, 0, 90], unit='deg').galactic.cartesian.xyz.value


def extract():
    """Optional rebuild from the cached corridor study."""
    from west_bridge import prepare
    d, endpoints = prepare()
    labels = pd.read_csv(ROOT/'west_shortlist.csv', dtype={'region': str})
    region = labels.set_index('source_id').region.map({'35447': 'east', '91779': 'west'})
    d['region'] = d.source_id.map(region)
    assert not d.loc[d.hsc, 'region'].notna().any()
    d.loc[d.hsc, 'region'] = 'HSC1001'
    sample = d.dropna(subset=['region'])[['region', 'source_id', *COLUMNS]]
    assert sample.source_id.is_unique and len(sample) == endpoints.n.sum()
    sample.sort_values(['region','source_id']).to_csv(ROOT/'west_motion_stars.csv', index=False, lineterminator='\n')


def vectors(stars):
    ra, dec, pmra, pmdec, pl = stars.T
    a, b = np.deg2rad([ra, dec])
    sight = np.stack([np.cos(a)*np.cos(b), np.sin(a)*np.cos(b), np.sin(b)], -1)
    east = np.stack([-np.sin(a), np.cos(a), np.zeros_like(a)], -1)
    north = np.cross(sight, east)
    motion = pmra[..., None]*east + pmdec[..., None]*north
    return sight @ GAL.T, motion @ GAL.T, pl


def circular(sight, distance, speed=236., radius=8.15):
    # Heliocentric Galactic axes, +x toward centre, +y along local rotation.
    distance = np.asarray(distance)
    x, y, _ = (sight * distance[..., None]).T
    x = x - radius
    return np.stack([y, -x, np.zeros_like(x)], -1) * (speed/np.hypot(x, y))[..., None]


def difference(a, b, da, db, speed=236., radius=8.15):
    da, db = np.asarray(da), np.asarray(db)
    u, p, _ = a
    v, q, _ = b
    normal = np.cross(u, v)
    normal /= np.linalg.norm(normal, axis=-1, keepdims=True)
    relative = K*(db[..., None]*q - da[..., None]*p)
    shear = circular(v, db, speed, radius) - circular(u, da, speed, radius)
    raw = (relative*normal).sum(axis=-1)
    rotation = (shear*normal).sum(axis=-1)
    return raw, rotation, raw-rotation


def compare(a, b):
    da, db = 1/a[2], 1/b[2]
    common = np.full_like(da, 3.)
    for model, x, y in [('shared', common, common), ('individual', da, db)]:
        raw, rotation, residual = difference(a, b, x, y)
        for term, values in [('observed', raw), ('rotation', rotation), ('residual', residual)]:
            lo, hi = np.percentile(values[1:], [2.5, 97.5])
            yield model, term, values[0], lo, hi


def main():
    stars = pd.read_csv(ROOT/'west_motion_stars.csv')
    endpoints = pd.read_csv(ROOT/'west_endpoints.csv').set_index('region')
    rng = np.random.default_rng(1001)
    samples = {}
    assert stars.source_id.is_unique and len(stars) == endpoints.n.sum()
    for label in ('east', 'west', 'HSC1001'):
        row = endpoints.loc[label]
        s = stars.loc[stars.region == label, COLUMNS].to_numpy()
        assert len(s) == row.n
        center = np.median(s, axis=0)
        np.testing.assert_allclose(center, row[COLUMNS], atol=1e-7, rtol=0)
        draws = rng.integers(len(s), size=(20000, len(s)))
        samples[label] = vectors(np.vstack([center, np.median(s[draws], axis=1)]))
    rows = [(i, j, *result) for i, j in combinations(samples, 2)
            for result in compare(samples[i], samples[j])]
    out = pd.DataFrame(rows, columns='first second distance term kms low95 high95'.split())
    out.to_csv(ROOT/'west_hsc_shear.csv', index=False, lineterminator='\n', float_format='%.5f')
    print(out.round(3).to_string(index=False))


if __name__ == '__main__':
    main()
