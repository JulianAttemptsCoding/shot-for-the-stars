"""Offset control fields for 1198 binaries. Keep the actual primary motion and parallax."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
import requests
root=Path(__file__).resolve().parent
cache=root.parent/'search/groups'
targets=pd.read_csv(root.parent/'triples/targets.csv')
origin=SkyCoord(targets.ra,targets.dec,unit='deg')
shift=origin.directional_offset_by(np.random.default_rng(7305).uniform(0,360,len(targets))*u.deg,120*u.arcsec)
def fetch(i):
    f=cache/f'offset_jul_{i}.csv'
    if f.exists():return
    cones=' OR '.join(f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{a.ra.deg:.7f},{a.dec.deg:.7f},0.009))" for a in shift[i:i+20])
    q="SELECT source_id,ra,dec,parallax,parallax_error,pmra,pmdec,ruwe,phot_g_mean_mag FROM gaiadr4.gaia_source WHERE phot_g_mean_mag<18 AND ("+cones+")"
    for _ in range(2):
        try:
            r=requests.get("https://gea.esac.esa.int/tap-server/tap/sync",params=dict(request="doQuery",lang="ADQL",format="csv",query=q),timeout=45)
            if r.ok and r.content.startswith(b'source_id'):
                f.write_bytes(r.content);return
        except requests.RequestException:pass
    print('missing',i,flush=True)
if __name__=='__main__':
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(fetch,range(0,len(targets),20)))
