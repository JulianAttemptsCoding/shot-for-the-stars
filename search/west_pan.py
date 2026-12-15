from west import folder,root
import requests
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from scipy.stats import theilslopes

def fetch():
    f=folder/'pan_wide.csv'
    if not f.exists():
        cols='objID,raMean,decMean,nDetections,gMeanPSFMag,gMeanPSFMagErr,iMeanPSFMag,iMeanPSFMagErr,zMeanPSFMag,zMeanPSFMagErr'
        r=requests.get('https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv',params=dict(ra=20.44,dec=57.34,radius=.41,columns='['+cols+']',**{'nDetections.gte':4,'iMeanPSFMag.gt':0,'pagesize':100000}),timeout=160)
        r.raise_for_status()
        assert b'raMean' in r.content[:500]
        f.write_bytes(r.content)
    p=pd.read_csv(f)
    print(len(p))
    assert len(p)<100000
    return p


def analyse():
    p=fetch()
    d=pd.read_csv(folder/'cone_west.csv')
    pos=SkyCoord(d.ra,d.dec,unit='deg')
    d=d[pos.separation(SkyCoord(20.44,57.34,unit='deg')).deg<.4].copy()
    coords=SkyCoord(p.raMean,p.decMean,unit='deg')
    pos=SkyCoord(d.ra,d.dec,unit='deg')
    j,r,_=pos.match_to_catalog_sky(coords)
    _,r2,_=pos.match_to_catalog_sky(coords,nthneighbor=2)
    ok=(r.arcsec<.2)&(r2.arcsec>1)
    s=pd.read_csv(root/'six_candidates.csv')
    seeds=d.source_id.isin(s[s.seed.isin([35447,91779])].source_id)
    targets=d.source_id.isin(pd.read_csv(root/'west_between.csv').source_id)
    assert targets.sum()==72 and not (targets&seeds).any()
    rng=np.random.default_rng(2994)
    rows=[]
    for band in ['g','z']:
        clean=ok.copy()
        for b in (band,'i'):
            d[b]=p[b+'MeanPSFMag'].values[j]
            clean&=(d[b].values>14)&(p[b+'MeanPSFMagErr'].values[j]>0)&(p[b+'MeanPSFMagErr'].values[j]<.1)
        h=d[seeds&clean]
        slope,intercept,*_=theilslopes(h[band]-h.i,h.i,method='joint')
        residual=abs(d[band]-d.i-slope*d.i-intercept)
        for faint in [0,1]:
            select=clean&((d.phot_g_mean_mag>=18.5)==faint)
            a=d[select&targets]
            ctrl=d[select&~targets&~seeds]
            sim=[]
            for x in a.itertuples():
                delta=abs(ctrl.phot_g_mean_mag-x.phot_g_mean_mag)
                distance=np.hypot(ctrl.pmra-x.pmra,ctrl.pmdec-x.pmdec)+abs(ctrl.parallax-x.parallax)*2
                ids=distance[delta<.3].nsmallest(25).index
                sim.append(rng.choice(residual.loc[ids].values,10000))
            obs=residual.loc[a.index].median()
            null=np.median(sim,axis=0)
            rows.append([band,faint,len(h),len(a),len(ctrl),obs,np.median(null),sum(null<=obs),len(null)])
    out=pd.DataFrame(rows,columns='band faint seeds used control median_abs expected count_le trials'.split())
    out.to_csv(root/'west_pan.csv',index=False,float_format='%.6f')
    print(out.round(4).to_string(index=False))
if __name__=='__main__':analyse()
