"""Download auditable cones from ESA and SIMBAD for the western peak."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import requests

ROOT = Path(__file__).resolve().parent
CACHE = ROOT/'groups'
GAIA = 'https://gea.esac.esa.int/tap-server/tap/sync'
SIMBAD = 'https://simbad.harvard.edu/simbad/sim-tap/sync'
# ICRS centre, motion, approximate corrected parallax. Freeze before field tests.
FIELDS = {
    'west': (19.88206, 57.48940, -1.15, -1.09, .34),
    'hsc1001': (17.57487, 57.72964, -1.07, -.96, .325),
    'hsc1021': (20.54438, 57.23680, -2.12, -1.09, .30),
}


def queries():
    for label, (ra, dec, x, y, _) in FIELDS.items():
        yield label, GAIA, f"""SELECT source_id,ra,dec,pmra,pmdec,parallax,
        pmra_error,pmdec_error,parallax_error,tentative_parallax_bias,
        phot_g_mean_mag,bp_rp,ruwe FROM gaiadr4.gaia_source
        WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.6))
        AND pmra BETWEEN {x-.65:.3f} AND {x+.65:.3f}
        AND pmdec BETWEEN {y-.65:.3f} AND {y+.65:.3f}
        AND phot_g_mean_mag<20.5 AND ruwe<1.4"""
    yield 'dr3', GAIA, """SELECT source_id,ra,dec,pmra,pmdec,parallax,pmra_error,pmdec_error,parallax_error,phot_g_mean_mag,bp_rp,ruwe FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',19.88206,57.4894,0.8)) AND pmra BETWEEN -2.2 AND -0.1 AND pmdec BETWEEN -2.15 AND -0.05 AND phot_g_mean_mag<19"""
    yield 'dr2', GAIA, """SELECT source_id,ra,dec,pmra,pmdec,parallax,parallax_error,phot_g_mean_mag
    FROM gaiadr2.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',19.88206,57.4894,0.16))
    AND phot_g_mean_mag < 20"""
    yield 'simbad', SIMBAD, """SELECT main_id,otype,ra,dec,pmra,pmdec,plx_value,nbref
    FROM basic WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',19.88206,57.4894,2))
    AND otype IN ('OpC','Cl*','As*','Cl?','C?*','MGr','*Ass','*Cl','GlC','Gr*','St*','St?','As?','OC?')"""


def fetch(item):
    label, url, query = item
    path = CACHE/f'priority_{label}.csv'
    if path.exists():
        return
    r = requests.get(url, params=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv',
                                     MAXREC=50000, QUERY=query), timeout=150)
    r.raise_for_status()
    if not r.content.startswith((b'source_id,', b'main_id,')) or not 2 < len(r.content.splitlines()) <= 50000:
        raise ValueError((label, r.text[:150]))
    path.write_bytes(r.content)
    print(label, len(r.content.splitlines())-1)


if __name__ == '__main__':
    CACHE.mkdir(exist_ok=True)
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(fetch, queries()))
