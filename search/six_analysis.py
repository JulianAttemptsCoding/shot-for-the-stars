import pandas as pd
import numpy as np
from astropy.coordinates import SkyCoord
from six_cones import root,fetch
from scipy.stats import theilslopes
def sky(d):
    return SkyCoord(d.ra,d.dec,unit='deg')
def analyse():
    seeds=pd.read_csv(root/'six_candidates.csv')
    cat=pd.read_csv(root/'six_fields.csv')
    mem=pd.read_csv(root.parent/'cassiopeia/data/noc_mem.csv')
    published=SkyCoord(l=mem.l,b=mem.b,unit='deg',frame='galactic')
    rows=[]
    for name,keys in [('west',[35447,91779]),('north',[73259,74835,70403]),('near',[52882])]:
        d=pd.read_csv(root/'groups'/f'cone_{name}.csv')
        assert len(d)<190000 and d.source_id.is_unique
        for k in keys:
            m=seeds[seeds.seed==k]
            q=cat[cat.seed==k].iloc[0]
            pos=SkyCoord(q.ra,q.dec,unit='deg')
            r=sky(d).separation(pos).arcmin
            z=np.maximum(np.hypot((d.pmra-q.pmra)/np.hypot(.05,d.pmra_error),(d.pmdec-q.pmdec)/np.hypot(.05,d.pmdec_error)),abs(d.parallax-q.plx)/np.hypot(.02,d.parallax_error))
            prior=sky(m).match_to_catalog_sky(published)[1].arcsec<2
            print(k,'noc matches',sum(prior))
            slope,intercept,*_=theilslopes(m.bp_rp,m.phot_g_mean_mag,method='joint')
            color=abs(d.bp_rp-slope*d.phot_g_mean_mag-intercept)<.25
            for low,hi in [(0,18.5),(18.5,19.5),(19.5,20.5)]:
                for cut in [1.8,2.5,3.2]:
                    eligible=(d.phot_g_mean_mag>=low)&(d.phot_g_mean_mag<hi)&(z<cut)
                    for radius in [3,6,10,14]:
                        inside=eligible&(r<radius)
                        outside=eligible&(r>=16)&(r<27)
                        scale=radius**2/(27**2-16**2)
                        rows.append([k,sum(prior),low,hi,cut,radius,sum(inside),sum(outside)*scale,sum(inside&color),sum(outside&color)*scale,sum(inside&~d.source_id.isin(m.source_id))])
    a=pd.DataFrame(rows,columns='seed published low high cut radius count expected colour expected_colour additional'.split())
    a.to_csv(root/'six_counts.csv',index=False,float_format='%.5f')
    print(a[(a.cut==2.5)&(a.radius==6)].round(2).to_string(index=False))
if __name__=='__main__':analyse()
