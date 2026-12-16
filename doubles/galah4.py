from pathlib import Path
import requests, io
from astropy.io import fits
import numpy as np
url='https://cloud.datacentral.org.au/teamdata/GALAH/public/GALAH_DR4/catalogs/galah_dr4_allstar_240705.fits'
def read(a,b):
    with requests.get(url,headers={'Range':f'bytes={a}-{b-1}'},stream=True,timeout=60) as r:
        assert r.status_code==206, r.status_code
        data=r.content
        assert len(data)==b-a and r.headers['Content-Range']==f'bytes {a}-{b-1}/757998720'
        return data

from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import pandas as pd
from astropy.coordinates import SkyCoord

root=Path(__file__).resolve().parent
cache=root.parent/'search/groups'
dest=cache/'galah_dr4_index.npy'
def fetch():
    head=read(0,69120)
    f=io.BytesIO(head)
    fits.Header.fromfile(f)
    h=fits.Header.fromfile(f)
    assert f.tell()==len(head) and h['NAXIS2']==917588
    cols=[fits.Column(name=h[f'TTYPE{i}'],format=h[f'TFORM{i}']) for i in range(1,h['TFIELDS']+1)]
    dt=fits.ColDefs(cols).dtype.newbyteorder('>')
    assert dt.itemsize==h['NAXIS1']==826
    fields=['sobject_id','tmass_id','gaiadr3_source_id','ra','dec']
    for name in fields:
        idx=dt.names.index(name)+1
        assert h.get('TSCAL'+str(idx),1)==1 and h.get('TZERO'+str(idx),0)==0
    def extract(i):
        start=len(head)+i*dt.itemsize
        end=len(head)+min(i+15000,h['NAXIS2'])*dt.itemsize
        for tries in range(3):
            try:
                data=read(start,end)
                a=np.frombuffer(data,dt)
                return np.rec.fromarrays([a[n].copy() for n in fields],names=fields),sha256(data).hexdigest()
            except (requests.RequestException,AssertionError):
                if tries==2:raise
    with ThreadPoolExecutor(4) as pool:
        blocks,hashes=zip(*pool.map(extract,range(0,h['NAXIS2'],15000)))
    assert len(set(hashes))==len(hashes)
    data=np.concatenate(blocks)
    assert len(data)==917588 and len(np.unique(data['sobject_id']))>900000
    np.save(dest,data,allow_pickle=False)
    print('SHA256 of block digests',sha256(''.join(hashes).encode()).hexdigest())

def match():
    data=np.load(dest,allow_pickle=False)
    assert len(data)==917588
    ok=np.isfinite(data['ra']) & np.isfinite(data['dec'])
    assert ok.sum()>=917500
    sky=SkyCoord(data['ra'][ok],data['dec'][ok],unit='deg')
    ids=data['gaiadr3_source_id']
    stars=pd.read_csv(root/'cache/stars.csv').set_index('source_id')
    sample=pd.read_csv(root.parent/'triples/targets.csv')
    print('Control matches in parent sample:',sample.source_id.isin(ids).sum(),'valid coordinates:',ok.sum())
    controls=sample.merge(pd.DataFrame(data),left_on='source_id',right_on='gaiadr3_source_id')
    separation=SkyCoord(controls.ra_x,controls.dec_x,unit='deg').separation(
        SkyCoord(controls.ra_y,controls.dec_y,unit='deg')).arcsec
    assert len(controls)==67 and separation.max()<1.21
    names=np.char.strip(data['tmass_id'])
    assert (names==b'00000011+0522500').any()
    rows=[]
    for a in pd.read_csv(root/'pairs.csv',dtype={'m2a':str,'m2b':str}).itertuples():
        for sid,alias in [(a.A,a.m2a),(a.B,a.m2b)]:
            r=stars.loc[sid]
            sep=sky.separation(SkyCoord(r.ra,r.dec,unit='deg')).arcsec
            near=np.flatnonzero(ok)[sep.argmin()]
            tm=int((names==alias.encode()).sum()) if isinstance(alias,str) else None
            rows.append(dict(field=a.wds,source_id=sid,gaia_id_hits=int((ids==sid).sum()),tmass_hits=tm,
                             within_10_arcsec=int((sep<10).sum()),nearest_arcsec=round(sep.min(),3),
                             nearest_sobject_id=data['sobject_id'][near]))
    out=pd.DataFrame(rows)
    out.to_csv(root/'galah4.csv',index=False,lineterminator='\n')
    print(out.to_string(index=False))

if __name__=='__main__':
    cache.mkdir(exist_ok=True,parents=True)
    if not dest.exists():fetch()
    match()
