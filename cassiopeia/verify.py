"""Rebuild and stress-test a compact Cassiopeia overdensity. No network access."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
from astropy.coordinates import SkyCoord

root=Path(__file__).resolve().parent
data=root/'data'
out=root/'results'
def read(name):
    return pd.read_csv(data/(name+'.csv'))
def xyz(d):
    a,b=np.radians([d.ra,d.dec])
    return np.c_[np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)]
def sep(d,centre):
    return np.degrees(2*np.arcsin(np.linalg.norm(xyz(d)-centre,axis=1)*.5))*60
def recover(d):
    v=np.c_[np.degrees(xyz(d))/.065,d.pmra/.15,d.pmdec/.15,d.parallax/.06]
    tree=cKDTree(v)
    n=tree.query_ball_point(v,1.42,return_length=True)
    top=np.where(n>=7)[0]
    wide=tree.query_ball_point(v[top],3.3,return_length=True)
    score=(n[top]-.04*wide)/np.sqrt(.04*wide+1)
    done=np.zeros(len(d),bool)
    for i in np.argsort(-score):
        k=top[i]
        if score[i]<3.4:break
        if done[k]:continue
        p=v[k]
        for _ in range(3):
            p=np.median(v[tree.query_ball_point(p,1.42)],axis=0)
        done[tree.query_ball_point(p,2.1)]=True
        if d.source_id.iloc[k]==531815430551081600:
            return d.iloc[tree.query_ball_point(p,1.43)].sort_values('phot_g_mean_mag')
    raise ValueError('No matching centre recovered')
s=read('hit20282')
if (data/'outer120_12_0_0.csv').exists():
    discovery=recover(read('outer120_12_0_0'))
    assert set(discovery.source_id)==set(s.source_id)
    print('Recovered discovery list')
ra,dec,pm,pn,pl=s[['ra','dec','pmra','pmdec','parallax']].median()
centre=xyz(pd.DataFrame({'ra':[ra],'dec':[dec]}))[0]
print(SkyCoord(ra,dec,unit='deg').galactic,pm,pn,pl)
def field(name):
    d=read(name)
    d['r']=sep(d,centre)
    d['t']=np.hypot((d.pmra-pm)/np.hypot(d.pmra_error,.05),(d.pmdec-pn)/np.hypot(d.pmdec_error,.05))
    d['z']=np.maximum(d.t,abs(d.parallax-pl)/np.hypot(.02,d.parallax_error))
    d['orig']=d.source_id.isin(s.source_id)
    assert d.orig.sum()==18
    return d[d.ruwe<1.45].copy()
g=field('deep20282')
g3=field('d320282')
rows=[]
for rel,d in [('DR4',g),('DR3',g3)]:
    for lo,hi in [(0,18.5),(18.5,19.5),(19.5,20.5)]:
        for cut in [1.8,2.5,3.2]:
            m=d[(d.z<cut)&(d.phot_g_mean_mag>=lo)&(d.phot_g_mean_mag<hi)]
            for radius in [3,4,6,9]:
                fieldN=m.r.between(12,28).sum()
                rows.append([rel,lo,hi,cut,radius,(m.r<radius).sum(),fieldN,fieldN*radius**2/(28**2-12**2)])
counts=pd.DataFrame(rows,columns='release low high cut radius observed comparison expected'.split())
counts.to_csv(out/'counts.csv',index=False)
main=counts[(counts.cut==2.5)&(counts.radius==6)]
print(main.round(2).to_string(index=False))
assert main.observed.tolist()==[24,9,32,32,53,124]
# Grid centres overlap, so the number of grid hits is descriptive only.
a,b=np.mgrid[-44:45,-44:45]
keep=(np.hypot(a,b)>=12)&(np.hypot(a,b)<=44)
grid=np.c_[a[keep],b[keep]]
def grid_check(d):
    points=np.c_[(d.ra-ra)*np.cos(np.radians(dec)),d.dec-dec]*60
    return cKDTree(points).query_ball_point(grid,6,return_length=True)
q=g[(g.z<2.5)&(g.phot_g_mean_mag<18.5)]
c=grid_check(q)
print('grids',len(c),np.median(c),max(c),sum(c>=24))
q=q[q.r<6].copy()
q.to_csv(out/'bright.csv',index=False)
# Test whether a mean colour trend extends to the unused, fainter sample.
from scipy.stats import theilslopes
slope,intercept,*_=theilslopes(s.bp_rp,s.phot_g_mean_mag,method='joint')
print('rank correlation',spearmanr(s.bp_rp,s.phot_g_mean_mag).statistic)
for lo in (18.5,19.5):
    faint=g[(g.z<2.5)&(g.phot_g_mean_mag>=lo)&(g.phot_g_mean_mag<lo+1)]
    aligned=faint[abs(faint.bp_rp-slope*faint.phot_g_mean_mag-intercept)<.2]
    print('faint colour',lo,sum(aligned.r<6),sum(aligned.r.between(12,28))*36/640)
# Check other measurements and flags.
f=read('fresh20282')
assert not f.unreliable_astrometry.any() and not f.unreliable_g_photometry.any()
assert set(s.source_id)==set(f.source_id)
z=s.merge(f[['source_id','ipd_frac_multi_peak','phot_variable_flag']],on='source_id')
z['arcmin']=sep(z,centre)
ir=read('infra20282')
dist,idx=cKDTree(xyz(ir)).query(xyz(z))
z['ir_arcsec']=dist*206265
for col in ['designation','j_m','k_m','ph_qual','cc_flg']:
    z[col]=ir.iloc[idx][col].values
    z.loc[z.ir_arcsec>=1.5,col]=np.nan
z=z.merge(g3[['source_id','parallax','pmra','pmdec']],on='source_id',how='left',suffixes=['','_DR3'])
z.to_csv(out/'stars.csv',index=False)
print('crossmatch',sum(z.ir_arcsec<1.5),sum(z.ph_qual=='AAA'),len(z.dropna(subset=['pmra_DR3'])))
print('no split images',sum(z.ipd_frac_multi_peak==0),'separation',cKDTree(xyz(s)).query(xyz(s),k=[2])[0].min()*206265)
for name in ['ucc','hunt24']:
    t=pd.read_csv(root.parent/'auriga/data'/f'{name}.csv').rename(columns={'RA_ICRS':'ra','DE_ICRS':'dec','RAdeg':'ra','DEdeg':'dec'})
    t['arcmin']=sep(t,centre)
    t=t.sort_values('arcmin')
    print(name,t.Name.iloc[0],t.arcmin.iloc[0])
    t.head(8).to_csv(out/f'{name}_nearest.csv',index=False)
sim=read('sim20282')
print('SIMBAD',len(sim),sum(sim.otype.str.contains('Cl|OpC|As\\*',na=False)))
mocks=pd.concat([pd.read_csv(f) for f in sorted(out.glob('null_outer*.csv'))])
for inner,outer in [(10,60),(12,60),(14,80)]:
    good=mocks[(mocks.n>=inner)&(mocks.total<=outer)]
    print(inner,outer,'real',sum(good.trial==0),'seed',sum(good.source_id.isin(s.source_id)&(good.trial==0)),'permuted',sum(good.trial>0))

