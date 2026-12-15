from pathlib import Path
import requests
import pandas as pd
root=Path(__file__).resolve().parent
data=root/'data'
out=root/'results'
def fetch():
    s=pd.read_csv(out/'pair_candidates.csv')
    for i,p in s.iterrows():
        f=data/f'epoch{i}.csv'
        if f.exists():continue
        u='https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detection.csv'
        r=requests.get(u,params=dict(ra=p.ra,dec=p.dec,radius=.004,pagesize=10000),timeout=65)
        r.raise_for_status()
        if b'obsTime' not in r.content[:3000]:raise ValueError(r.text[:200])
        f.write_bytes(r.content)
        print(i,len(r.content),flush=True)
import numpy as np
from astropy.coordinates import SkyCoord
def measure(i,p):
    d=pd.read_csv(data/f'epoch{i}.csv')
    assert len(d)<10000
    b=pd.read_csv(out/'bright.csv').set_index('source_id').loc[p.primary]
    pos=SkyCoord(d.ra,d.dec,unit='deg')
    d['dp']=pos.separation(SkyCoord(b.ra,b.dec,unit='deg')).arcsec
    d['ds']=pos.separation(SkyCoord(p.ra,p.dec,unit='deg')).arcsec
    d['sn']=d.psfFlux/d.psfFluxErr
    def nearby(k):
        return d[d[k]<.4].sort_values(k).drop_duplicates('imageID')
    bb,ff=nearby('dp'),nearby('ds')
    m=ff.merge(bb,on=['imageID','filterID','obsTime'],suffixes=['','_primary'])
    return d,bb,ff,m
s=pd.read_csv(out/'pair_candidates.csv')
def vector(a,b):
    dx,dy=a.spherical_offsets_to(b)
    return np.stack([dx.mas,dy.mas],axis=-1)
def relative(m):
    return vector(SkyCoord(m.ra_primary,m.dec_primary,unit='deg'),SkyCoord(m.ra,m.dec,unit='deg'))
def gvec(p):
    b=pd.read_csv(out/'bright.csv').set_index('source_id').loc[p.primary]
    return vector(SkyCoord(b.ra,b.dec,unit='deg'),SkyCoord(p.ra,p.dec,unit='deg'))
from astropy.time import Time
def check():
    rows=[]
    stats=[]
    diagnostics=[]
    rng=np.random.default_rng(29523)
    geom=pd.read_csv(out/'pair_geometry.csv').set_index('lead')
    for i,p in s.iterrows():
        d,b,f,m=measure(i,p)
        selected=(m.sn>=5)&(m.sn_primary>=5)&(m.psfQf>.9)&(m.psfQf_primary>.9)
        for group,keep in [('full',m.sn.notna()),('quality',selected),('i',selected&(m.filterID==3))]:
            v=m[keep].sort_values('obsTime').copy()
            if v.empty:
                stats.append([i+1,group,len(b),len(f),0,0]+[np.nan]*10)
                continue
            r=relative(v)
            offset=r-gvec(p)
            v['dx'],v['dy']=offset.T
            v['year']=Time(v.obsTime.to_numpy(),format='mjd').jyear
            v['day']=np.floor(v.obsTime)
            if group=='quality':
                for j,x in enumerate(v.itertuples()):
                    rows.append([i+1,x.imageID,x.obsTime,x.filterID,x.sn,x.psfMajorFWHM,x.dx,x.dy,np.linalg.norm(r[j])*.001,np.degrees(np.arctan2(*r[j]))%360])
            nights=v.groupby('day')[['year','dx','dy']].median()
            t=(nights.year.values-2017.5)[:,None]
            delta=nights[['dx','dy']].values
            if group=='quality':
                x=(t-t.mean()).ravel()
                fit=(x@delta)/(x@x)
                sharp=v[v.psfMajorFWHM<=v.psfMajorFWHM.median()]
                soft=v[v.psfMajorFWHM>v.psfMajorFWHM.median()]
                diagnostics.append([i+1,*fit,v.psfMajorFWHM.median(),sharp.dx.median(),soft.dx.median(),sharp.dy.median(),soft.dy.median()])
            # Average nightly displacements with the Gaia position as a fixed anchor.
            draw=rng.integers(len(t),size=(10000,len(t)))
            slope=np.sum((t*delta)[draw],axis=1)/np.sum((t*t)[draw],axis=1)
            centre=np.sum(t*delta,axis=0)/np.sum(t*t)
            lo,hi=np.quantile(slope,[.025,.975],axis=0)
            pm=geom.loc[i+1,['dpmra','dpmdec']].to_numpy(dtype=float)
            residual=np.linalg.norm(delta-t*pm,axis=1)
            stats.append([i+1,group,len(b),len(f),len(v),len(t),v.year.min(),v.year.max(),np.median(residual),np.median(np.linalg.norm(t*pm,axis=1)),centre[0],lo[0],hi[0],centre[1],lo[1],hi[1]])
    a=pd.DataFrame(stats,columns='lead selection primary secondary paired days first last median_residual_mas predicted_shift_mas east lo_e hi_e north lo_n hi_n'.split())
    b=pd.DataFrame(rows,columns='lead image_id mjd filter_id snr fwhm dx_mas dy_mas sep_arcsec pa_deg'.split())
    a.to_csv(out/'epoch_summary.csv',index=False,float_format='%.5f')
    b.to_csv(out/'epoch_measures.csv',index=False,float_format='%.6f')
    q=pd.DataFrame(diagnostics,columns='lead ps1_only_east ps1_only_north median_fwhm sharper_east_mas broader_east_mas sharper_north_mas broader_north_mas'.split())
    q.to_csv(out/'epoch_sensitivity.csv',index=False,float_format='%.5f')
    assert list(a[a.selection=='quality'].paired)==[0,7,11,0,37]
    print(q.round(2).to_string(index=False))
if __name__=='__main__':check()
