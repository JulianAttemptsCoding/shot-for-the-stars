"""Independent photometric timing of two candidate eclipsing systems."""
from pathlib import Path
import io
from zipfile import ZipFile

import pandas as pd
import numpy as np
from scipy.optimize import least_squares
from astropy.io import fits
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.time import Time
from astropy.wcs import WCS

ROOT = Path(__file__).resolve().parent
CACHE = ROOT.parents[1]/'search/groups'
# TIC, Gaia DR4 ID, cache prefix, positions, TESS sectors with QLP data.
STARS = [(68814850,3412462601706164224,'new',74.612112,22.1002777,[43,44]),
         (299346246,1821669559232536832,'alt',297.783676,19.069785,[14,41,54])]


def write(df,name):
    df.to_csv(ROOT/(name+'.csv'),index=False,lineterminator='\n',float_format='%.10f')


def reduce_sector(star,i):
    tic,_,key,ra,dec,_ = star
    with fits.open(CACHE/f'alias_{tic}_qlp{i:04}') as h:
        assert int(h[0].header['TICID'])==tic
        d = h[1].data
        d = d[(d['QUALITY']==0)&np.isfinite(d['SAP_FLUX'])]
        t = d['TIME'].astype(float)
        y = d['SAP_FLUX'].astype(float)
        y /= np.median(y)
    with ZipFile(CACHE/f'alias_{key}_s{i}.zip') as z:
        with fits.open(io.BytesIO(z.read(z.namelist()[0]))) as h:
            x0,y0 = WCS(h[2].header).world_to_pixel(SkyCoord(ra,dec,unit='deg'))
            a = h[1].data
            a = a[(a['QUALITY']==0)&np.isfinite(a['FLUX']).all(axis=(1,2))]
            image = a['FLUX'].astype(float)
            time = a['TIME'].astype(float)
    yy,xx = np.indices(image.shape[1:])
    rr = np.hypot(xx-x0,yy-y0)
    image -= np.median(image[:,rr>3],axis=1)[:,None,None]
    low = t[y<(.94 if key in ('new','alt') else .963)]
    rows = []
    width = {'new':.225,'alt':.105,'63894419':.23,'364822480':.15,'454543162':.12}[key]
    for g in np.split(low,np.where(np.diff(low)>.12)[0]+1):
        if len(g)<4:
            continue
        rough = .5*(g.min()+g.max())
        dt = t-rough
        edge = (abs(dt)>1.2*width)&(abs(dt)<2.4*width)
        if min(sum(edge&(dt<0)),sum(edge&(dt>0)))<2:
            continue
        norm = y/np.polyval(np.polyfit(dt[edge],y[edge],1),dt)
        inside = np.flatnonzero(abs(dt)<width)
        # Only time dips bracketed on both sides at 5% below the local continuum.
        if max(norm[inside[:2]])<(.95 if key in ('new','alt') else .98) or max(norm[inside[-2:]])<(.95 if key in ('new','alt') else .98):
            continue
        weight = np.maximum(1-norm[inside],0)
        mid = np.average(t[inside],weights=weight)
        # Paired branch comparison suppresses gaps in the sampling.
        u = np.linspace(.02*width,.92*width,80)
        sol = least_squares(lambda b:np.interp(rough+b[0]+u,t,norm)-
                            np.interp(rough+b[0]-u,t,norm),[0.],bounds=(-.28*width,.28*width),
                            diff_step=1e-4,xtol=1e-12)
        center = rough+sol.x[0]
        near = abs(time-center)<.32*width
        outer = (abs(time-center)>1.18*width)&(abs(time-center)<2.3*width)
        if not near.any() or not outer.any():
            continue
        diff = np.median(image[outer],axis=0)-np.median(image[near],axis=0)
        diff -= np.median(diff[rr>3])
        wt = np.maximum(diff,0)*(rr<2.1)
        offset = np.hypot(np.average(xx-x0,weights=wt),np.average(yy-y0,weights=wt))
        # Broader aperture as a check on centroid bias from the target mask.
        wt2 = np.maximum(diff,0)*(rr<3)
        wide = np.hypot(np.average(xx-x0,weights=wt2),np.average(yy-y0,weights=wt2))
        rows.append(dict(wide_pix=wide,tic=tic,sector=i,center=center,moment=mid,
                         depth=1-norm[inside].min(),gap_min=np.max(np.diff(t[inside]))*1440,
                         offset_pix=offset,n_image=int(near.sum())))
    return rows,pd.DataFrame(dict(tic=tic,sector=i,t=t,flux=y))


def ground(star):
    tic,_,key,ra,dec,_ = star
    d = pd.read_csv(CACHE/f'alias_{key}_ztf')
    d['sep'] = SkyCoord(d.ra,d.dec,unit='deg').separation(SkyCoord(ra,dec,unit='deg')).arcsec
    d = d[(d.sep<1)&(d.catflags==0)&d.magerr.between(.001,.06)].copy()
    d = d.sort_values('magerr').drop_duplicates('expid').sort_values('mjd')
    d['dm'] = d.mag-d.groupby('oid').mag.transform('median')
    # Mid exposure, UTC to geocentric BJD TDB.
    utc = Time(d.mjd.to_numpy()+d.exptime.to_numpy()/172800,format='mjd',scale='utc')
    pos = get_body_barycentric('earth',utc.tdb)
    d['t'] = utc.tdb.jd-2457000+SkyCoord(ra,dec,unit='deg').cartesian.xyz.value@pos.xyz.value*499.004784/86400
    d['tic'] = tic
    return d[['tic','oid','expid','t','filtercode','dm','magerr','sep']].copy()


def orbit(events,period,method='center'):
    t = events[method].to_numpy()
    secondary = events.secondary.to_numpy()
    epochs = np.rint((t-t[0])/period-.5*secondary)
    design = np.column_stack([np.ones(len(t)),epochs])
    if secondary.any():
        design = np.column_stack([design,secondary])
    return np.linalg.lstsq(design,t,rcond=None)[0]


def offsets(t,model):
    origin,p,*delays = model
    dt = np.array([(t-origin-delay+p/2)%p-p/2 for delay in [0]+delays])
    which = np.abs(dt).argmin(axis=0)
    return dt[which,np.arange(len(t))],which


def check(star):
    tic,_,key,*_ = star
    tables = [reduce_sector(star,i) for i in star[-1]]
    e = pd.DataFrame([r for rows,_ in tables for r in rows])
    e['secondary'] = e.depth<.145
    p = pd.read_csv(CACHE/f'alias_{key}_orb').period.iloc[0]
    fit = orbit(e,p)
    print(tic,'TESS',fit,'moment',orbit(e,p,'moment'))
    e['oc_min'] = offsets(e.center.to_numpy(),fit)[0]*1440
    z = ground(star)
    z['dt'],z['secondary'] = offsets(z.t.to_numpy(),fit)
    z['night'] = np.floor(z.t).astype(int)
    print('controls',len(z),z.sep.max(),'O-C',e.oc_min.abs().max())
    print(z[abs(z.dt)<.12].groupby(['secondary','filtercode']).dm.agg(['min','median','max','count']))
    print(z[z.dm>.08][['t','dt','dm']].round(4).to_string(index=False)[-550:])
    return e,pd.concat([lc for _,lc in tables]),z,fit


if __name__=='__main__':
    for star in STARS:
        check(star)
