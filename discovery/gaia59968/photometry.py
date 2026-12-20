"""Compare TESS signals at the binary, a brighter neighbor and background."""
from pathlib import Path
import io
import zipfile

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.timeseries import LombScargle
from astropy.wcs import WCS

ROOT=Path(__file__).resolve().parent
CACHE=ROOT.parents[1]/'search/groups'
ID=5996887295822366976
CONTROL=5996887501980805760


def cutout(n):
    path=CACHE/f'clock59968_{n}.fits'
    if not path.exists():
        r=requests.get('https://mast.stsci.edu/tesscut/api/v0.1/astrocut',
                       params=dict(ra=241.504211,dec=-40.114426,y=11,x=11,units='px',sector=n),timeout=100)
        r.raise_for_status()
        with zipfile.ZipFile(io.BytesIO(r.content)) as z:
            key=next(k for k in z.namelist() if k.endswith('.fits'))
            path.parent.mkdir(parents=True,exist_ok=True)
            path.write_bytes(z.read(key))
    return fits.open(path)


def fit(t,y,period):
    phase=2*np.pi*(t-1600)/period
    matrix=np.column_stack([np.ones(len(t)),t-t.mean(),np.cos(phase),np.sin(phase)])
    a,b=np.linalg.lstsq(matrix,y,rcond=None)[0][-2:]
    return np.hypot(a,b),np.arctan2(b,a)/(2*np.pi)%1


def sector(n,p):
    sources=pd.read_csv(ROOT/'field.csv').set_index('source_id').loc[[ID,CONTROL]]
    with cutout(n) as h:
        d=h[1].data
        t=d['TIME'].astype(float)
        f=d['FLUX'].astype(float)
        use=(d['QUALITY']==0)&np.isfinite(t)&np.isfinite(f).all(axis=(1,2))
        x,y=WCS(h[2].header).world_to_pixel_values(sources.ra.values,sources.dec.values)
        assert h[0].header['SECTOR']==n
    t,f=t[use],f[use]
    yy,xx=np.indices(f.shape[1:])
    r,r2=[np.hypot(xx-u,yy-v) for u,v in zip(x,y)]
    bg=np.median(f[:,(r>4)&(r2>4)],axis=1)
    keep=bg<np.percentile(bg,95)
    t,f,bg=t[keep],f[keep],bg[keep]
    f=f-bg[:,None,None]
    assert t.ptp()>15 if hasattr(t,'ptp') else np.ptp(t)>15
    result=[]
    series={'btjd':t,'background':bg}
    for label,mask in [('core',r<1),('wide',r<1.6),('neighbor',r2<1)]:
        a=f[:,mask].sum(axis=1)
        flux=a/np.median(a)-1
        series[label]=flux
    pd.DataFrame(series).to_csv(ROOT/f'sector{n}.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    for label,a in list(series.items())[1:]:
        use=np.abs(a-np.median(a))<8*np.median(np.abs(a-np.median(a)))
        u=t[use]
        z=a[use]-np.polyval(np.polyfit(u,a[use],1),u)
        ls=LombScargle(u,z)
        freq,power=ls.autopower(minimum_frequency=1/6,maximum_frequency=2,samples_per_peak=30)
        peak=1/freq[power.argmax()]
        row=dict(sector=n,area=label,points=len(u),peak=peak,power=max(power))
        for name,period in [('orb',p),('half',p/2),('twice',2*p),('reported',3.04)]:
            amp,phase=fit(u,z,period)
            row[name]=ls.power(1/period)
            row[name+'_amp']=amp
            row[name+'_phase']=phase
        result.append(row)
    for period in [p,p/2,3.04]:
        amp,_=fit(t,f.reshape(len(t),-1),period)
        i,j=np.unravel_index(np.argmax(amp),r.shape)
        print(n,round(period,4),'amplitude peak distance in pixels',round(r[i,j],2),round(r2[i,j],2))
    return result


def main():
    d=pd.read_csv(ROOT/'orb.csv').set_index('solution_type')
    assert d.source_id.eq(ID).all()
    p=d.loc['SB1','period']
    result=pd.DataFrame([x for n in [12,39] for x in sector(n,p)])
    result.to_csv(ROOT/'periods.csv',index=False)
    print(result[['sector','area','peak','power','orb','half','twice','reported','orb_amp','half_amp','half_phase']].round(4).to_string(index=False))


if __name__=='__main__':
    main()
