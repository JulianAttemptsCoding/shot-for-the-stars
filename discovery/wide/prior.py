"""Check Puppis against both public Zenodo 12791391 tables at J2016.0."""
import hashlib

import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy import units as u
from astropy.time import Time

from fetch import CACHE, OUT, ROOT


def records():
    seen = set()
    for kind, md5 in [('acceleration','619238e4efe46d78a8b8d69030f99b43'),
                      ('orbital','2450b11787a331516034975c0e9c7cb5')]:
        path = CACHE / f'astrometric_binaries_{kind}_solutions.fits'
        if not path.exists():
            path.parent.mkdir(exist_ok=True, parents=True)
            response = requests.get('https://zenodo.org/records/12791391/files/'+path.name, timeout=90)
            response.raise_for_status()
            if hashlib.md5(response.content).hexdigest() != md5:
                raise ValueError("checksum mismatch")
            path.write_bytes(response.content)
        assert hashlib.md5(path.read_bytes()).hexdigest() == md5
        d = fits.getdata(path)
        assert np.all((d.ref_epoch1 == 2016) & (d.ref_epoch2 == 2016))
        pairs = {tuple(sorted(pair)) for pair in zip(d.source_id1, d.source_id2)}
        overlap = len(seen & pairs)
        seen.update(pairs)
        coords = [SkyCoord(d[f'ra{i}'], d[f'dec{i}'], unit='deg') for i in (1,2)]
        assert all(np.isfinite(c.ra.deg).all() and np.isfinite(c.dec.deg).all() for c in coords)
        yield kind, d, pairs, coords, overlap
    assert len(seen) == 14791


def matches(ids, points, pairs, coords):
    distances = np.array([[a.separation(b).arcsec for b in coords] for a in points])
    same = np.maximum(distances[0,0], distances[1,1])
    reverse = np.maximum(distances[0,1], distances[1,0])
    return (tuple(sorted(ids)) in pairs, np.min(distances),
            np.count_nonzero(np.minimum(same,reverse) < 2))


def main():
    stars = pd.read_csv(ROOT/'triples/astrometry.csv')
    epoch = SkyCoord(stars.ra.values*u.deg, stars.dec.values*u.deg, pm_ra_cosdec=stars.pmra.values*u.mas/u.yr,
                     pm_dec=stars.pmdec.values*u.mas/u.yr, obstime='J2017.5',
                     distance=1000/stars.parallax.values*u.pc)
    points = epoch.apply_space_motion(new_obstime=Time('J2016')).icrs
    rows = []
    for name, d, pairs, coords, overlap in records():
        control = (d.source_id2[0],d.source_id1[0])
        recovered = matches(control, [coords[1][0],coords[0][0]], pairs, coords)
        assert recovered[0] and recovered[2] == 1
        hit, nearest, spatial = matches(stars.source_id, points, pairs, coords)
        rows.append(dict(table=name,rows=len(d),previous_overlap=overlap,exact_pair=hit,
                         any_component=np.isin(stars.source_id,np.r_[d.source_id1,d.source_id2]).any(),
                         closest_arcsec=nearest,position_pairs=spatial,control_a=control[0],
                         control_b=control[1],control_matches=recovered[2]))
    output = pd.DataFrame(rows)
    print(output.to_string(index=False))
    output.to_csv(OUT/'puppis_prior.csv',index=False)


if __name__ == '__main__':
    main()
