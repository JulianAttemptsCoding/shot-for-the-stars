from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io.votable import parse_single_table
from astropy.coordinates import SkyCoord
root=Path(__file__).resolve().parent
data=root/'data'
out=root/'results'
def sky(x):
    return SkyCoord(x.ra.values,x.dec.values,unit='deg')
g=pd.read_csv(data/'deep20282.csv')
s=pd.read_csv(data/'hit20282.csv')
ra,dec,pm,pn,pl=s[['ra','dec','pmra','pmdec','parallax']].median()
r=sky(g).separation(SkyCoord(ra,dec,unit='deg')).arcmin
z=np.maximum(np.hypot((g.pmra-pm)/np.hypot(g.pmra_error,.05),(g.pmdec-pn)/np.hypot(g.pmdec_error,.05)),abs(g.parallax-pl)/np.hypot(.02,g.parallax_error))
q=g[(r<9)&(z<3)&(g.ruwe<1.45)]
rows=[]
for name in ['lrs','mrs']:
    d=parse_single_table(str(data/(name+'.xml'))).to_table(use_names_over_ids=True).to_pandas()
    for group,stars in [('seed',s),('expanded',q)]:
        i,dist,_=sky(stars).match_to_catalog_sky(sky(d))
        rows.append([name,group,len(stars),len(d),d.designation.nunique(),min(dist.arcsec),sum(dist.arcsec<2)])
a=pd.DataFrame(rows,columns='survey selection stars spectra designations closest_arcsec matches_2arcsec'.split())
print(a.to_string(index=False))
a.to_csv(out/'lamost12.csv',index=False,float_format='%.4f')
