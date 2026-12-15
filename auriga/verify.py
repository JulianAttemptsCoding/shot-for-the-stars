"""Local Auriga tests. Run with Python 3, numpy, pandas, matplotlib and scipy."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

BASE=Path(__file__).resolve().parent
data=BASE/'data'
out=BASE/'results'
out.mkdir(exist_ok=True)
def read(prefix):
    return pd.read_csv(data/f'{prefix}79793.csv')
def sky(d):
    a,b=np.deg2rad([d.ra,d.dec])
    return np.c_[np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)]
def separation(d,a,b):
    p=sky(pd.DataFrame(dict(ra=[a],dec=[b])))
    return np.degrees(2*np.arcsin(np.linalg.norm(sky(d)-p,axis=1)/2))

seed=read('hit')
ra,dec,pm,pn,pl=seed[['ra','dec','pmra','pmdec','parallax']].median()
def field(name):
    d=read(name)
    d['r']=60*separation(d,ra,dec)
    d['seed']=d.source_id.isin(seed.source_id)
    d['dpl']=abs(d.parallax-.322)/np.hypot(d.parallax_error,.025)
    d['z']=np.hypot((d.pmra-pm)/np.hypot(d.pmra_error,.065),(d.pmdec-pn)/np.hypot(d.pmdec_error,.065))
    d['selected']=(d.ruwe<1.45)&(d.dpl<2.5)&(d.z<2.5)
    return d
g=field('deep')
old=field('d3')
assert len(seed)==len(seed.source_id.unique())==16
assert g.seed.sum()==old.seed.sum()==16 and not g.source_id.duplicated().any()
for c in ['pmra','pmdec','parallax']:
    assert np.allclose(g.set_index('source_id').loc[seed.source_id,c],seed[c])
s=seed.drop(columns=['s','dp','r']).merge(old[['source_id','parallax','pmra','pmdec']],on='source_id',suffixes=['','_dr3'])
ir=read('infra')
dist,idx=cKDTree(sky(ir)).query(sky(s))
s['ir_offset_arcsec']=206265*dist
secure=s.ir_offset_arcsec<1
ir=ir.iloc[idx].reset_index(drop=True)
for key in ['designation','j_m','h_m','k_m','ph_qual','cc_flg']:
    s[key]=ir[key].where(secure)
clean=(s.ph_qual=='AAA')&(s.cc_flg=='000')
print('2MASS matches, clean, median separation',secure.sum(),clean.sum(),s.loc[secure,'ir_offset_arcsec'].median())
print('clean infrared rank correlation',spearmanr(s.loc[clean,'j_m'],(s.j_m-s.k_m)[clean]).statistic)
s.to_csv(out/'bright.csv',index=False)
q=g[g.selected&(g.r<9)].sort_values('phot_g_mean_mag')
q.to_csv(out/'neighbourhood.csv',index=False)
print('centre (deg), PM (mas/yr), parallax (mas)',ra,dec,pm,pn,pl)
print('physical scale',1000/pl,1000/pl*np.tan(np.radians(9/60)))
for fieldname,d,far in [('DR4',g,50),('DR3',old,28)]:
    x=d[d.seed]
    print(fieldname,'PM and parallax scatter',x[['pmra','pmdec','parallax']].std().round(4).to_list())
    print('no catalog velocity',x.radial_velocity.isna().sum())
records=[]
for rel,d,far in [('DR4',g,50),('DR3',old,28)]:
    for lo,hi in [(0,18.5),(18.5,19.5),(19.5,20.5)]:
        for radius in [6,9,12]:
            a=d[d.selected&(d.phot_g_mean_mag>=lo)&(d.phot_g_mean_mag<hi)]
            N=sum(a.r<radius)
            bg=sum((a.r>=15)&(a.r<far))
            records.append([rel,lo,hi,radius,N,bg,far,bg*radius**2/(far**2-15**2)])
controls=pd.DataFrame(records,columns=['release','G_low','G_high','radius_arcmin','count','control_count','outer_arcmin','expected'])
controls.to_csv(out/'counts.csv',index=False)
print(controls[controls.radius_arcmin==9].round(2).to_string(index=False))
for path,x,y,col in [('ucc','RA_ICRS','DE_ICRS','Name'),('hunt24','RAdeg','DEdeg','Name'),('sim79793','ra','dec','main_id')]:
    z=pd.read_csv(data/(path+'.csv')).rename(columns={x:'ra',y:'dec'})
    if path.startswith('sim'):z=z[z.otype.str.contains('Cl|OpC',na=False)].copy()
    z['arcmin']=60*separation(z,ra,dec)
    print(path,len(z),z.nsmallest(4,'arcmin')[[col,'arcmin']].round(2).to_dict('records'))
    z.nsmallest(12,'arcmin').to_csv(out/(path+'_nearest.csv'),index=False)

