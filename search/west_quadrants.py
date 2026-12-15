"""Check whether a single quadrant or previously selected stars drive the excess."""
from west import folder,root
import pandas as pd
import numpy as np
from astropy.coordinates import SkyCoord
from scipy.stats import fisher_exact
seeds=pd.read_csv(root/'six_fields.csv').set_index('seed').loc[[35447,91779]]
candidates=pd.read_csv(root/'six_candidates.csv')
centre=SkyCoord(20.44,57.34,unit='deg')
def sky(a):
    return SkyCoord(a.ra,a.dec,unit='deg')
rows=[]
for release in [3,4]:
    for i in [0,1]:
        d=pd.read_csv(folder/('repeat3.csv' if release==3 else f'assoc{i}.csv'))
        d=d[(d.phot_g_mean_mag>=18.5)==bool(i)].copy()
        radius=sky(d).separation(centre).deg
        outside=sky(d).match_to_catalog_sky(sky(seeds))[1].arcmin>=8
        unused=sky(d).match_to_catalog_sky(sky(candidates))[1].arcsec>1
        delta=np.hypot(d.pmra+1.15,d.pmdec+1.14)
        p=abs(d.parallax-.30) if release==3 else abs(d.parallax-d.tentative_parallax_bias-.335)
        quadrant=np.where(d.dec>=57.34,'N','S')
        quadrant=np.char.add(quadrant,np.where(d.ra>=20.44,'E','W'))
        cut=[.1,.16][i]
        span=[.08,.16][i]
        for label,width,pl in [('fixed',cut,span),('wide',.20,.20)]:
            main=(delta<width)&(p<pl)
            side=delta.between(.22,.36)&(p<pl)
            for exc in ['none','NE','NW','SE','SW']:
                good=outside&unused&(quadrant!=exc)
                area=good&(radius<.4)
                comparison=good&(radius>=.45)&(radius<.8)
                n,m=sum(main&area),sum(side&area)
                a,b=sum(main&comparison),sum(side&comparison)
                odds,prob=fisher_exact([[n,m],[a,b]],alternative='greater')
                rows.append([release,i,label,exc,n,m,a,b,m*a/b,odds,prob])
t=pd.DataFrame(rows,columns='release faint cut omitted n side outer outer_side expected odds nominal_p'.split())
t.to_csv(root/'west_quadrants.csv',float_format='%.7g',index=False)
print(t[(t.cut=='fixed')&t.omitted.isin(['none','NE'])].round(3).to_string(index=False))
