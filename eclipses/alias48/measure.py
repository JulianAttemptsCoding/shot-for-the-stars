"""Time eclipses without consulting the Gaia orbit. TESSCut cache shared with search."""
import io
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.time import Time
from scipy.optimize import minimize_scalar

ROOT = Path(__file__).resolve().parent
CACHE = ROOT.parents[1]/'search/groups'
SECTORS = [7,34,61,88,111]
TARGET = SkyCoord(121.11161,-10.68624,unit='deg')


def save(t, name):
    t.to_csv(ROOT/name,index=False,float_format='%.10f',lineterminator='\n')


def light(sector):
    with ZipFile(CACHE/f'alias_s{sector}.zip') as z:
        data = z.read(next(x for x in z.namelist() if x.endswith('.fits')))
    with fits.open(io.BytesIO(data)) as hd:
        d = hd[1].data
        assert hd[1].header['BJDREFI']==2457000 and hd[1].header['TIMESYS']=='TDB'
        x,y = WCS(hd[2].header).world_to_pixel(TARGET)
        good = (d['QUALITY']==0)&np.isfinite(d['TIME'])&np.isfinite(d['FLUX']).all(axis=(1,2))
        t = d['TIME'][good].astype(float)
        raw = t-d['TIMECORR'][good]
        # Replace the FFI correction with a geocentric light-time at the target.
        # The neglected spacecraft displacement contributes order one second.
        grid = np.linspace(raw.min(),raw.max(),150)
        pos = get_body_barycentric('earth',Time(grid+2457000,format='jd',scale='tdb'))
        bjd = raw+np.interp(raw,grid,TARGET.cartesian.xyz.value @ pos.xyz.value)*499.004784/86400
        f = d['FLUX'][good].astype(float)
    yy,xx = np.indices((7,7))
    r = np.hypot(xx-x,yy-y)
    f -= np.median(f[:,r>3],axis=1)[:,None,None]
    out = pd.DataFrame(dict(sector=sector,t=bjd,ffi=t))
    for label,radius in [('small',1.35),('main',1.85),('large',2.55)]:
        flux = f[:,r<radius].sum(axis=1)
        out[label] = flux/np.median(flux)
    return out, f, (x,y)


def center(t,flux,c):
    dt = t-c
    outer = (abs(dt)>.17)&(abs(dt)<.36)
    assert outer.sum()>=8
    fit = np.polyfit(dt[outer],flux[outer],1)
    y = flux/np.polyval(fit,dt)
    # Match the two branches of the eclipse at equal time offsets.
    def asymmetry(mid):
        u = np.linspace(.003,.12,100)
        a,b = np.interp(mid-u,t,y),np.interp(mid+u,t,y)
        return np.mean((a-b)**2)
    mid = minimize_scalar(asymmetry,bounds=(c-.035,c+.035),method='bounded',
                          options={'xatol':1e-10}).x
    inside = abs(t-mid)<.13
    moment = np.average(t[inside],weights=np.maximum(1-y[inside],0))
    depth = 1-np.median(y[abs(t-mid)<.012])
    return mid,depth,moment


def events(sector):
    d,f,(x,y) = light(sector)
    t = d.t.values
    low = t[d.main<.89]
    rows = []
    for group in np.split(low,np.where(np.diff(low)>.18)[0]+1):
        if len(group)<5 or np.ptp(group)<.09:
            continue
        c = (group.min()+group.max())/2
        mid,depth,moment = center(t,d.main.values,c)
        dt = abs(t-mid)
        outside = (dt>.17)&(dt<.36)
        diff = np.median(f[outside],axis=0)-np.median(f[dt<.04],axis=0)
        yy,xx = np.indices(diff.shape)
        weights = np.maximum(diff,0)*(np.hypot(xx-x,yy-y)<2.5)
        dx,dy = [np.average(v,weights=weights) for v in (xx-x,yy-y)]
        rows.append(dict(sector=sector,mid=mid,depth=depth,moment=moment,
                         small=center(t,d.small.values,c)[0],large=center(t,d.large.values,c)[0],
                         dx=dx,dy=dy,offset_pixels=np.hypot(dx,dy),
                         max_gap_min=np.diff(t[dt<.12]).max()*1440))
    return d,pd.DataFrame(rows)


def fit(e,method='mid'):
    # Separate intercepts allow unequal spacing of primary and secondary.
    design = np.c_[np.ones(len(e)),e.k/2,e.deep.astype(int)]
    return np.linalg.lstsq(design,e[method],rcond=None)[0]


def predict(e,coef):
    return coef[0]+coef[1]*e.k/2+coef[2]*e.deep


def analyze():
    curves,rows = zip(*(events(i) for i in SECTORS))
    e = pd.concat(rows,ignore_index=True)
    t0 = e.mid.iloc[0]
    first = e[e.sector==7].mid.values
    step = np.median(first[2:]-first[:-2])/2
    e['k'] = np.rint((e.mid-t0)/step).astype(int)
    assert abs(e.mid-t0-e.k*step).max()<step/4 and e.k.is_unique
    e['deep'] = e.k%2==1
    early = fit(e[e.sector<=34])
    e['forecast_min'] = (e.mid-predict(e,early))*1440
    result = fit(e)
    e['oc_sec'] = (e.mid-predict(e,result))*86400
    save(e,'eclipses.csv')
    save(pd.concat(curves,ignore_index=True),'flux.csv')
    trials = []
    for method in ['mid','small','large','moment']:
        for skip in [0]+SECTORS:
            start,p,shift = fit(e[e.sector!=skip],method)
            trials.append(dict(method=method,omit_sector=skip,shallow_epoch=start,
                               period=p,deep_offset_seconds=shift*86400))
    save(pd.DataFrame(trials),'fits.csv')
    print(e[['sector','k','mid','depth','offset_pixels','max_gap_min','forecast_min','oc_sec']].round(4).to_string(index=False))
    print('initial step, early fit, full fit',step,early,result)
    return e


if __name__ == '__main__':
    analyze()
