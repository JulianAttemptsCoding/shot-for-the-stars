"""Check epochs using the Gaia DR4 commanded scan law."""
import numpy as np
import pandas as pd
import requests
import io
from gaia_export import ROOT,get
from challenge import ROWS
def fetch_scans():
    file=ROOT/'scan_region.csv.gz'
    if file.exists():
        return pd.read_csv(file)
    sample=pd.read_csv(ROOT/'prior_screen.csv')
    cuts=[]
    for j in (1,2):
        for i in ROWS:
            r,d=sample.loc[i,['ra1','dec1']]
            da=1.15/np.cos(np.deg2rad(d))
            cuts.append(f'(ra_fov{j} BETWEEN {r-da:.7f} AND {r+da:.7f} AND dec_fov{j} BETWEEN {d-1.15:.7f} AND {d+1.15:.7f})')
    query='SELECT TOP 50000 jd_time,bjd_fov1,ra_fov1,dec_fov1,scan_angle_fov1,bjd_fov2,ra_fov2,dec_fov2,scan_angle_fov2 FROM gaiadr4.commanded_scan_law WHERE '+' OR '.join(cuts)
    r=requests.post('https://gea.esac.esa.int/tap-server/tap/sync',data=dict(LANG='ADQL',QUERY=query,FORMAT='csv',REQUEST='doQuery',MAXREC=50000),timeout=115)
    if not r.ok or not r.content.startswith(b'jd_time,'):
        raise ValueError(r.text[:320])
    scan=pd.read_csv(io.BytesIO(r.content))
    assert 0<len(scan)<50000
    scan.to_csv(file,index=False)
    return scan
