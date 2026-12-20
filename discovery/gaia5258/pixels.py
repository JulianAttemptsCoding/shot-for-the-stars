"""TESSCut field and sky subtraction for Gaia 5258142235029970816."""
import io
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.wcs import WCS

ROOT = Path(__file__).resolve().parent
CACHE = ROOT.parents[1]/'search/groups'
ID = '5258142235029970816'
RA, DEC = 153.97029576, -58.95584071
SECTORS = (9,10,36,37)


def get(n):
    path = CACHE/f'clock5258_{n}.fits'
    if not path.exists():
        r = requests.get('https://mast.stsci.edu/tesscut/api/v0.1/astrocut',
                         params=dict(ra=RA,dec=DEC,y=11,x=11,units='px',sector=n),timeout=90)
        r.raise_for_status()
        with zipfile.ZipFile(io.BytesIO(r.content)) as z:
            key, = [k for k in z.namelist() if k.endswith('.fits')]
            path.parent.mkdir(parents=True,exist_ok=True)
            path.write_bytes(z.read(key))
    return fits.open(path)


def pixels(n):
    with get(n) as h:
        assert h[0].header['SECTOR']==n
        d=h[1].data
        t=d['TIME'].astype(float)
        f=d['FLUX'].astype(float)
        use=(d['QUALITY']==0)&np.isfinite(t)&np.isfinite(f).all(axis=(1,2))
        w=WCS(h[2].header)
    t,f=t[use],f[use]
    med=np.median(f,axis=0)
    bg=np.median(f[:,med<=np.percentile(med,20)],axis=1)
    keep=bg<np.percentile(bg,95)
    assert np.ptp(t[keep])>15
    return t[keep],f[keep]-bg[keep,None,None],bg[keep],w
