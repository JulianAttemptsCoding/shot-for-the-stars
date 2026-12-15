"""Same aperture on both Gaia releases, with and without the initial stars."""
from pathlib import Path
from west_extra import fetch,folder,root
from astropy.coordinates import SkyCoord
from scipy.spatial import cKDTree
import astropy.units as u
import pandas as pd
import numpy as np
import io

def sky(d):
    return SkyCoord(d.ra,d.dec,unit='deg')

def compare(raw):
    s=pd.read_csv(root/'six_candidates.csv')
    seeds=pd.read_csv(root/'six_fields.csv').set_index('seed')
    sh=pd.read_csv(root/'west_shuffle.csv')
    g=pd.read_csv(root/'west_photometry.csv')
    points=[]
    for k in g.seed:
        a=seeds.loc[k]
        row=sh[(sh.seed==k)&(sh.low>0)&(sh.quality==1)].iloc[0]
        points.extend([(k,'seed',a.ra,a.dec),(k,'faint1',row.ra1,row.dec1),(k,'faint2',row.ra2,row.dec2)])
    cen=SkyCoord(20.44,57.34,unit='deg')
    x,y=np.mgrid[-42:43,-42:43]
    grid=cen.spherical_offsets_by(x.ravel()*u.arcmin,y.ravel()*u.arcmin)
    grid=grid[grid.separation(cen).arcmin<=42]
    for k in g.seed:
        grid=grid[grid.separation(sky(seeds.loc[k])).arcmin>12]
    v=grid.cartesian.xyz.value.T
    res=[]
    for version,path in [(3,folder/'repeat3.csv'),(4,folder/'cone_west.csv')]:
        d=pd.read_csv(path)
        assert len(d)<130000 and d.source_id.is_unique
        pos=sky(d)
        vec=pos.cartesian.xyz.value.T
        r=2*np.sin(np.deg2rad(.1)/2)
        for k,name,ra,dec in points:
            row=g[g.seed==k].iloc[0]
            selection=pos.separation(SkyCoord(ra,dec,unit='deg')).arcmin<6
            nearby=sky(raw).separation(SkyCoord(ra,dec,unit='deg')).arcmin<6
            pl=(abs(d.parallax-row.DR3_pl) if version==3 else abs(d.parallax-d.tentative_parallax_bias-row.DR4_corrected_pl))
            motion=np.hypot(d.pmra-row.pmra,d.pmdec-row.pmdec)
            z=np.maximum(np.hypot((d.pmra-row.pmra)/np.hypot(.05,d.pmra_error),(d.pmdec-row.pmdec)/np.hypot(.05,d.pmdec_error)),pl/np.hypot(.02,d.parallax_error))
            for label,mask in [('z',z<2.5),('fixed',(motion<.2)&(pl<.15)),('precise',(z<2.5)&(d.parallax_error<.18))]:
                for low,high in [(0,18.5),(18.5,20.5)]:
                    ok=mask&(d.phot_g_mean_mag>=low)&(d.phot_g_mean_mag<high)
                    counts=cKDTree(vec[ok]).query_ball_point(v,r,return_length=True)
                    m=d[ok&selection]
                    extended=s[s.seed.isin([35447,35428,91779,91814])]
                    # Positions also catch changed identifiers between releases.
                    extra=sum(sky(m).match_to_catalog_sky(sky(extended))[1].arcsec>1) if len(m) else 0
                    nraw=len(set(raw.source_id[nearby])&set(m.source_id)) if version==4 else -1
                    res.append([version,k,name,ra,dec,label,low,len(m),extra,nraw,counts.mean(),np.mean(counts>=len(m)),m.parallax_error.median(),m.bp_rp.median()])
    out=pd.DataFrame(res,columns='release seed site ra dec cut low observed outside_all_seeds in_original_patch mean fraction_ge median_error colour'.split())
    out.to_csv(root/'west_repeat.csv',index=False,float_format='%.5f')
    print(out[(out.cut=='z') & ((out.site=='seed')|(out.low>0))][['release','seed','site','low','observed','outside_all_seeds','in_original_patch','mean','fraction_ge']].round(3).to_string(index=False))

def prior():
    lines=[l for l in (folder/'aj171.tsv').read_text(encoding='utf8').splitlines() if l and not l.startswith('#')]
    t=pd.read_csv(io.StringIO('\n'.join([lines[0]]+lines[3:])),sep='\t')
    assert 170<=len(t)<1000
    d=pd.read_csv(root/'six_fields.csv').set_index('seed').loc[[35447,91779]]
    idx,sep,_=sky(d).match_to_catalog_sky(SkyCoord(t._RAJ2000,t._DEJ2000,unit='deg'))
    print('AJ 171',len(t),t.Cluster.iloc[idx].tolist(),sep.deg)

if __name__=='__main__':
    import sys
    fetch()
    prior()
    compare(pd.read_csv((Path(sys.argv[1]) if len(sys.argv)>1 else folder)/'outer128_-7_0_0.csv'))
