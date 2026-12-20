"""Independent aperture test at two sky orientations. Uses cached public cutouts."""
from pathlib import Path
from zipfile import ZipFile
import io
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from astropy.timeseries import LombScargle
from fit import HERE,RAW,ID

def sector(sec):
    cat=pd.read_csv(RAW/'field7.csv',dtype={'source_id':str}).set_index('source_id')
    with ZipFile(RAW/f'tess7s{sec}.zip') as z,fits.open(io.BytesIO(z.read(z.namelist()[0]))) as h:
        d=h[1].data
        assert 45<=h[1].header['1CRV5P']<=2084 and 1<=h[1].header['2CRV5P']<=2040
        w=WCS(h[2].header)
        xs,ys=w.world_to_pixel_values(cat.ra,cat.dec)
        ix=cat.index.get_loc(ID)
        x,y=xs[ix],ys[ix]
        t=d['TIME'].astype(float)
        f=d['FLUX'].astype(float)
        use=(d['QUALITY']==0)&np.isfinite(t)&np.isfinite(f).all(axis=(1,2))
        f=f[use]
        t=t[use]
    yy,xx=np.indices(f.shape[1:])
    r=np.hypot(xx-x,yy-y)
    m=np.median(f,axis=0)
    background=np.median(f[:,m<=np.percentile(m,20)],axis=1)
    use=background<np.percentile(background,95)
    t,f=t[use],f[use]-background[use,None,None]
    shape=f.shape[1:]
    t-=t.mean()
    flux=f[:,r<1.65].sum(axis=1)
    use=(flux>np.quantile(flux,.01))&(flux<np.quantile(flux,.99))
    t,f,flux=t[use],f[use],flux[use]
    F=flux/np.median(flux)-np.polyval(np.polyfit(t,flux/np.median(flux),2),t)
    ls=LombScargle(t,F)
    nu,p=ls.autopower(minimum_frequency=.12,maximum_frequency=1.,samples_per_peak=100)
    k=nu[p.argmax()]
    A=np.column_stack([t**j for j in range(3)]+[np.sin(2*np.pi*t*k),np.cos(2*np.pi*t*k)])
    beta=np.linalg.lstsq(A,f.reshape(len(f),-1),rcond=None)[0][-2:]
    V=beta.reshape(2,*shape)
    vec=V[:,r<1.65].sum(axis=1)
    diff=(vec@beta).reshape(shape)/np.linalg.norm(vec)
    ypeak,xpeak=np.unravel_index(diff.argmax(),shape)
    near=np.argsort(np.hypot(xs-x,ys-y))[1]
    for radius in [1.65,2.5]:
        def measure(img):
            weights=np.maximum(img,0)*(r<radius)
            cx,cy=[np.sum(axis*weights)/weights.sum() for axis in (xx,yy)]
            return [np.hypot(cx-x,cy-y)*21,np.hypot(cx-xs[near],cy-ys[near])*21,cx-x,cy-y]
        c0,c1,dx,dy=measure(diff)
        yield dict(sector=sec,n=len(t),period=1/k,power=p.max(),power_1d6=ls.power(1/1.603943),
                   power_5d=ls.power(1/5.28643),amp=np.linalg.norm(vec)/np.median(flux),
                   aperture=radius,target_arcsec=c0,neighbor_arcsec=c1,dx=dx,dy=dy,
                   peak_pix=np.hypot(xpeak-x,ypeak-y),neighbor=cat.index[near])
if __name__=='__main__':
    out=pd.DataFrame([row for s in [11,101] for row in sector(s)])
    out.to_csv(HERE/'positions.csv',index=False)
    print(out.round(4).to_string(index=False))
