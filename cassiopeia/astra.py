"""Stream the public DR19 Astra Lite FITS table and retain a tiny sky cone only."""
import requests,gzip,io
import numpy as np
from astropy.io import fits
url='https://data.sdss.org/sas/dr19/spectro/astra/0.6.0/summary/astraMWMLite-0.6.0.fits.gz'
def header(stream):
    buf=b''
    while True:
        chunk=stream.read(2880)
        if not chunk:
            if not buf:return None
            raise EOFError()
        buf+=chunk
        if any(chunk[i:i+8]==b'END     ' for i in range(0,len(chunk),80)):
            return fits.Header.fromstring(buf.decode('ascii'))
with requests.get(url,stream=True,timeout=100) as r:
    r.raise_for_status()
    with gzip.GzipFile(fileobj=r.raw) as stream:
        primary=header(stream)
        assert primary['NAXIS']==0
        h=header(stream)
        import pandas as pd
        from pathlib import Path
        frames=[]
        while h:
            assert h['XTENSION']=='BINTABLE' and h['PCOUNT']==0
            n,width=h['NAXIS2'],h['NAXIS1']
            fields=['sdss_id','gaia_dr3_source_id','ra','dec','v_rad','e_v_rad']
            print(n,width,flush=True)
            for i in range(0,n,20000):
                rows=min(20000,n-i)
                h['NAXIS2']=rows
                payload=stream.read(width*rows)
                assert len(payload)==width*rows
                pad=bytes(-len(payload)%2880)
                with fits.open(io.BytesIO(primary.tostring().encode()+h.tostring().encode()+payload+pad)) as hd:
                    d=hd[1].data
                    x=np.radians(d['ra'].astype(float)-19.3029569)
                    y=np.radians(d['dec'].astype(float))
                    y0=np.radians(68.1296113)
                    near=np.sin((y-y0)/2)**2+np.cos(y)*np.cos(y0)*np.sin(x/2)**2<np.sin(np.radians(.35)/2)**2
                    if near.any():
                        frames.append(pd.DataFrame({k:d[k][near].tolist() for k in fields}))
            stream.read(-n*width%2880)
            h=header(stream)
        result=pd.concat(frames,ignore_index=True) if frames else pd.DataFrame(columns=fields)
        print('cone rows',len(result))
        result.to_csv(Path(__file__).resolve().parent/'data/astra.csv',index=False)
