import pandas as pd
from pathlib import Path
from astropy.coordinates import SkyCoord
base=Path(__file__).resolve().parent
out=base/'results'
s=pd.read_csv(out/'pair_candidates.csv')
p=pd.read_csv(base/'data/stack.csv')
assert len(p)<100000
p=p[p.primaryDetection==1].reset_index(drop=True)
c=SkyCoord(s.ra,s.dec,unit='deg')
field=SkyCoord(p.raStack,p.decStack,unit='deg')
i,dist,_=c.match_to_catalog_sky(field)
z=p.iloc[i].reset_index(drop=True)
z['arcsec']=dist.arcsec
z['source_id']=s.source_id
z['matched']=z.arcsec<.4
for b in 'grizy':
    col=b+'PSFMag'
    z[col]=z[col].where(z.matched&(z[col]>0)&(z[col+'Err']>0)&(z[col+'Err']<.15))
z['gi']=z.gPSFMag-z.iPSFMag
z['ri']=z.rPSFMag-z.iPSFMag
z['iz']=z.iPSFMag-z.zPSFMag
keep=['source_id','arcsec','matched','gPSFMag','rPSFMag','iPSFMag','zPSFMag','gi','ri','iz']
z[keep].to_csv(out/'pair_stack.csv',index=False,float_format='%.5f')
assert z.matched.sum()==3
from vizier_members import read_table
rows=[]
for label in ['wds','elbadry']:
    t=read_table(base/'data'/f'vizmem_{label}.tsv')
    target=pd.read_csv(out/'bright.csv')
    targets=SkyCoord(target.ra,target.dec,unit='deg')
    stars=SkyCoord(t._RAJ2000,t._DEJ2000,unit='deg')
    d=targets.match_to_catalog_sky(stars)[1].arcsec
    ids=set(s.source_id)|set(s.primary)
    hits=len(ids.intersection(set(t.Source1)|set(t.Source2))) if label=='elbadry' else None
    rows.append([label,len(t),min(d),hits])
pd.DataFrame(rows,columns='catalogue entries nearest_to_bright_arcsec id_overlap'.split()).to_csv(out/'pairs_prior.csv',index=False,float_format='%.5f')
