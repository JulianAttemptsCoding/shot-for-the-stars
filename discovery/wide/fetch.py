"""Download free public Gaia DR4 tables. Reuse frozen primary IDs by default."""
import argparse
import io
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy import units as u
from astropy.coordinates import SkyCoord

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
CACHE = ROOT / 'search/groups'
TAP = 'https://gea.esac.esa.int/tap-server/tap/sync'
PARENT = """SELECT TOP 30000 b.source_id,b.period,b.period_error,b.eccentricity,b.semi_amplitude_primary,b.center_of_mass_velocity,b.center_of_mass_velocity_error,b.rv_n_obs_primary,g.ra,g.dec,g.parallax,g.parallax_error,g.pmra,g.pmdec,g.pmra_error,g.pmdec_error,g.phot_g_mean_mag,g.ruwe FROM gaiadr4.nss_two_body_orbit b JOIN gaiadr4.gaia_source g ON b.source_id=g.source_id WHERE b.solution_type='SB1' AND b.period BETWEEN 1.0 AND 30 AND b.period_error<0.0005*b.period AND b.rv_n_obs_primary>=18 AND b.semi_amplitude_primary>=20 AND g.parallax>0.7 AND g.parallax_over_error>30 AND g.ruwe<1.3 AND g.pm>5 AND g.phot_g_mean_mag BETWEEN 7.0 AND 13.5"""
COLS = ('source_id,ra,dec,parallax,parallax_error,pmra,pmdec,pmra_error,pmdec_error,'
        'phot_g_mean_mag,ruwe,bp_rp,radial_velocity,radial_velocity_error')


def tap(query, path, limit=10000):
    if path.exists():
        return pd.read_csv(path)
    response = requests.post(TAP, data=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv',
                                            QUERY=query, MAXREC=limit), timeout=180)
    if not response.ok or not response.content.startswith(b'source_id,'):
        raise ValueError((response.status_code, response.text[:320]))
    table = pd.read_csv(io.BytesIO(response.content))
    if len(table) >= limit:
        raise ValueError("possible truncation")
    path.parent.mkdir(exist_ok=True, parents=True)
    tmp = path.with_suffix('.part')
    tmp.write_bytes(response.content)
    tmp.replace(path)
    return table


def targets():
    saved = OUT/'primaries.csv'
    if saved.exists():
        return pd.read_csv(saved)
    a = tap(PARENT, CACHE/'probe_dec17.csv', 30010)
    old = pd.read_csv(ROOT/'triples/targets.csv')
    b = SkyCoord(a.ra, a.dec, unit='deg').galactic.b.deg
    pool = a[(abs(b)>12) & ~a.source_id.isin(old.source_id) & (a.parallax>1.0)]
    stars = pool.nsmallest(2400, 'center_of_mass_velocity_error').copy()
    assert len(stars) == stars.source_id.nunique() == 2400
    sky = SkyCoord(stars.ra, stars.dec, unit='deg')
    offset = sky.directional_offset_by(np.random.default_rng(171226).uniform(0,360,len(stars))*u.deg,
                                      120*u.arcsec)
    stars['ora'], stars['odec'] = offset.ra.deg, offset.dec.deg
    stars.to_csv(saved, index=False)
    return stars


def batch(work):
    i, part = work
    centers = [(x.ra,x.dec) for x in part.itertuples()] + [(x.ora,x.odec) for x in part.itertuples()]
    cones = ' OR '.join(f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.8f},{dec:.8f},0.005))"
                        for ra,dec in centers)
    query = f"SELECT {COLS} FROM gaiadr4.gaia_source WHERE phot_g_mean_mag<19.5 AND ({cones})"
    for trial in range(2):
        try:
            result = tap(query, CACHE/f'wide17_{i}.csv')
            assert set(part.source_id) <= set(result.source_id)
            print(i, len(result), flush=True)
            return
        except (requests.RequestException, ValueError, AssertionError) as exc:
            print('error', i, str(exc)[:280], flush=True)
            if not trial:
                time.sleep(4)
    raise RuntimeError(f"retry batch {i}")


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--pilot', action='store_true')
    args = parser.parse_args()
    table = targets()
    batch((0,table.iloc[:40]))
    if not args.pilot:
        with ThreadPoolExecutor(2) as pool:
            list(pool.map(batch, [(i,table.iloc[i:i+40]) for i in range(40,len(table),40)]))
