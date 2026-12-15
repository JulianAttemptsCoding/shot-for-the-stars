"""Field comparison with the closest apparent kinematic neighbours."""
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
root=Path(__file__).resolve().parent
data=root/'data'
out=root/'results'
t=pd.read_parquet(root.parent/'search/groups/UCC_members.parquet',columns=['name','Source','RA_ICRS','DE_ICRS','Plx','pmRA','pmDE'])
def sky(d):
    return SkyCoord(d.ra,d.dec,unit='deg')
def center(d):
    return SkyCoord(d.ra.median(),d.dec.median(),unit='deg')
s=pd.read_csv(data/'fresh20282.csv')
c=center(s)
r=c.separation(SkyCoord(t.RA_ICRS,t.DE_ICRS,unit='deg')).deg
u=t[r<4].copy()
u['sep']=r[r<4]
z=u.groupby('name').agg(n=('Source','size'),sep=('sep','min'),pl=('Plx','median'),pm=('pmRA','median'),pn=('pmDE','median'))
z['offset']=np.hypot(z.pm-s.pmra.median(),z.pn-s.pmdec.median())
z=z[(z.n>=3)&z.pl.between(.1,.5)].sort_values('offset')
z.to_csv(out/'nearby_groups.csv',float_format='%.5f')
m=pd.read_csv(data/'nearby.csv').merge(t,left_on='source_id',right_on='Source')
m['shift']=sky(m).separation(SkyCoord(m.RA_ICRS,m.DE_ICRS,unit='deg')).arcsec
print('matched',len(m),m['shift'].max())
m=m[m['shift']<1]
def corrected(d):
    return d.parallax-d.tentative_parallax_bias
samples={'candidate':s,**dict(list(m.groupby('name')))}
rows=[]
for key,d in samples.items():
    for flag in ['all','bright','clipped']:
        x=d[d.ruwe<1.45].copy()
        x['pl']=corrected(x)
        x=x.dropna(subset=['pl','pmra','pmdec'])
        if flag=='bright':x=x[x.phot_g_mean_mag<18.5]
        if flag=='clipped':
            x=x[(abs(x.pl-x.pl.median())<.10)&(np.hypot(x.pmra-x.pmra.median(),x.pmdec-x.pmdec.median())<.20)]
        p=np.average(x.pl,weights=1/(x.parallax_error**2+.015**2))
        rows.append([key,flag,len(x),c.separation(center(d)).deg,p,x.pl.median(),x.pmra.median(),x.pmdec.median(),x.pmra.std(),x.pmdec.std(),x.radial_velocity.count()])
a=pd.DataFrame(rows,columns='sample selection n separation_deg weighted_pl median_pl pmra pmdec sd_ra sd_dec nrv'.split())
a.to_csv(out/'neighbour_motion.csv',index=False,float_format='%.5f')
print(a.round(3).to_string(index=False))
d=pd.read_csv(data/'corridor.csv')
assert len(d)<160000
d=d[d.ruwe<1.45].copy()
d['pl']=corrected(d)
end=center(samples['cwwdl13054'])
length=c.separation(end).arcmin
pa=c.position_angle(end)
dr=c.separation(sky(d)).arcmin
angle=c.position_angle(sky(d))-pa
along=dr*np.cos(angle)
side=dr*np.sin(angle)
refs=a[a.selection=='all'].set_index('sample')
def residual(k):
    ref=refs.loc[k]
    return np.maximum(np.hypot((d.pmra-ref.pmra)/np.hypot(.05,d.pmra_error),(d.pmdec-ref.pmdec)/np.hypot(.05,d.pmdec_error)),abs(d.pl-ref.weighted_pl)/np.hypot(.02,d.parallax_error))
p=residual('candidate')
q=residual('cwwdl13054')
print('length',length,'matched',len(d))
rows=[]
for mode,stat in [('seed',p),('either',np.minimum(p,q))]:
    for cut in [1.8,2.5,3.2]:
        for width in [4,6,9]:
            keep=stat<cut
            mid=keep&(along>=12)&(along<length-12)
            central=mid&(abs(side)<width)
            off=mid&(abs(side)>=2*width)&(abs(side)<4*width)
            rows.append([mode,cut,width,sum(keep&(dr<width)),sum(keep&(end.separation(sky(d)).arcmin<width)),sum(central),sum(off)/2])
b=pd.DataFrame(rows,columns='mode cut width seed_count neighbour_count between flank_expectation'.split())
b.to_csv(out/'corridor.csv',index=False)
print(b[b.width==6].to_string(index=False))
orig=pd.read_csv(out/'bright.csv')
current=d[(dr<6)&(p<2.5)]
print('common with earlier aperture',len(set(current.source_id)&set(orig.source_id)))
# Conditional resampling of the supplied membership lists.
rng=np.random.default_rng(1512)
def sample(x):
    y=x[x.ruwe<1.45]
    j=rng.integers(0,len(y),size=(10000,len(y)))
    w=1/(y.parallax_error.to_numpy()[j]**2+.015**2)
    pl=(w*corrected(y).to_numpy()[j]).sum(axis=1)/w.sum(axis=1)
    return np.c_[pl,np.median(y.pmra.to_numpy()[j],axis=1),np.median(y.pmdec.to_numpy()[j],axis=1)]
rows=[]
ref=sample(s)
for key in ['cwwdl13054','fsr0549']:
    diff=ref-sample(samples[key])
    for j,k in enumerate(['pl','pmra','pmdec']):
        rows.append([key,k,*np.quantile(diff[:,j],[.025,.50,.975])])
boot=pd.DataFrame(rows,columns='name component lo median hi'.split())
boot.to_csv(out/'sample_offsets.csv',index=False,float_format='%.5f')
print(boot.round(3).to_string(index=False))
assert len(m)==50 and set(current.source_id)==set(orig.source_id) and len(s)==18
