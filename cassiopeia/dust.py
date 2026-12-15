import pandas as pd,numpy as np
from pathlib import Path
base=Path(__file__).resolve().parent
d=pd.read_csv(base/'data/dust.csv')
s=pd.read_csv(base/'data/fresh20282.csv')
d['r']=np.hypot((d.ra-s.ra.median())*np.cos(np.deg2rad(s.dec.median())),d.dec-s.dec.median())*60
d['pl']=d.parallax-d.tentative_parallax_bias
d['delta']=np.hypot(d.pmra-s.pmra.median(),d.pmdec-s.pmdec.median())
f=d[(d.delta>.5)&~d.source_id.isin(s.source_id)&(d.parallax_error<.05)]
from scipy.spatial import cKDTree
def xyz(t):
    a,b=np.deg2rad([t.ra,t.dec])
    return np.c_[np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)]
ir=pd.read_csv(base/'data/infra20282.csv',dtype={'cc_flg':str})
dist,k=cKDTree(xyz(ir)).query(xyz(f))
v=f.assign(sep=dist*206265).reset_index(drop=True)
v=v.join(ir.iloc[k][['j_m','k_m','ph_qual','cc_flg']].reset_index(drop=True))
v=v[(v.sep<.8)&(v.ph_qual=='AAA')&(v.cc_flg=='000')&(v.pl>0)&(v.parallax_error/v.pl<.1)].copy()
v['mk']=v.k_m-10+5*np.log10(v.pl)
v['jk']=v.j_m-v.k_m
v['E']=(v.jk-.64)/(.7927-.3026)

out=base/'results'
assert 10000<len(d)<150000 and not set(v.source_id)&set(s.source_id)
rows=[]
for radius in [6,21]:
    for lo,hi in [(.15,.23),(.23,.33),(.33,.45),(.45,.6),(.6,.8),(.8,1),(1,1.5),(1.5,3)]:
        sample=f[(f.r<radius)&(f.pl>lo)&(f.pl<=hi)]
        rows.append([radius,lo,hi,len(sample),*sample.ag.quantile([.25,.5,.75]),sample.ebpminrp.median()])
t=pd.DataFrame(rows,columns='radius_arcmin min_pl max_pl n ag_q25 ag_med ag_q75 ebprp_med'.split())
t.to_csv(out/'dust_profile.csv',float_format='%.4f',index=False)
rng=np.random.default_rng(1776)
rows=[]
for lo,hi in [(.15,.22),(.22,.33),(.33,.45),(.45,.6)]:
    for radius in [6,10,14.7]:
        for half in [.25,.4,.55]:
            u=v[(v.r<radius)&(v.pl>lo)&(v.pl<=hi)&(abs(v.mk+1.35)<half)]
            if len(u)<3:continue
            boot=np.median(rng.choice(u.E.values,(3000,len(u))),axis=1)
            rows.append([lo,hi,radius,half,len(u),u.jk.median(),*u.E.quantile([.25,.5,.75]),*np.quantile(boot,[.025,.975]),u.logg.median()])
a=pd.DataFrame(rows,columns='min_pl max_pl radius halfwidth n jk_med q25 median q75 bootstrap025 bootstrap975 logg_med'.split())
a.to_csv(out/'clump_sensitivity.csv',index=False,float_format='%.4f')
print(a[(a.min_pl==.22)].round(3).to_string(index=False))
u=v[(v.r<14.7)&v.pl.between(.22,.33)&(abs(v.mk+1.35)<.4)]
assert len(u)==30 and u.source_id.is_unique
u[['source_id','r','pl','parallax_error','mk','jk','E','logg']].sort_values('r').to_csv(out/'clump_tracers.csv',index=False,float_format='%.5f')
xp=pd.read_csv(base/'data/xp20282.csv')
print('halpha',xp.ew_espels_halpha_probability.describe().round(3).to_dict())
print('n and maximum',len(u),u.sep.max())
w=pd.read_csv(base/'data/infra_wise.csv',dtype={'cc_flags':str})
assert len(w)<20000
dist,ids=cKDTree(xyz(w)).query(xyz(s))
g=w.iloc[ids].reset_index(drop=True).copy()
g['source_id']=s.source_id.to_numpy()
g['arcsec']=dist*206265
g['clean']=(g.arcsec<1.5)&g.ph_qual.str.match('^[AB][AB]')&(g.ext_flg==0)&(g.nb==1)&g.cc_flags.str.startswith('00')
g['W1_W2']=g.w1mpro-g.w2mpro
g['sigma']=np.hypot(g.w1sigmpro,g.w2sigmpro)
g['W2_W3']=np.where(g.ph_qual.str[2].isin(['A','B']),g.w2mpro-g.w3mpro,np.nan)
z=g[['source_id','designation','arcsec','ph_qual','cc_flags','nb','clean','W1_W2','sigma','W2_W3']].merge(xp[['source_id','ew_espels_halpha_probability']],on='source_id',how='left',validate='one_to_one')
z.loc[z.arcsec>=1.5,['designation','ph_qual','cc_flags','nb','W1_W2','sigma','W2_W3']]=np.nan
z.sort_values('source_id').to_csv(out/'youth_checks.csv',index=False,float_format='%.5f')
print('wise',sum(g.arcsec<1.5),g.clean.sum(),g[g.clean].W1_W2.agg(['min','median','max']).to_dict(),g[g.clean].W2_W3.count())
# Alternative RC calibration and independent optical-infrared colour.
x=u.phot_g_mean_mag-u.k_m-2.18
ag=x+.3026*u.E
print('clump G-K excess, AG estimate, Gaia AG',x.median(),ag.median(),u.ag.median())
print('difference median, MAD',np.median(ag-u.ag),np.median(abs(ag-u.ag-np.median(ag-u.ag))))
print('smaller radius',ag[u.r<6].median())
print('MK implied',np.median(u.mk-.3026*u.E))
from scipy.spatial.distance import pdist
angle=pdist(xyz(u))*3437.747
delta=pdist(u.E.to_numpy()[:,None])
rng=np.random.default_rng(7654)
def trend(delta):
    return np.median(delta[angle>12])-np.median(delta[angle<5])
observed=trend(delta)
null=np.array([trend(pdist(rng.permutation(u.E.values)[:,None])) for j in range(2000)])
print('differential',sum(angle<5),sum(angle>12),np.median(delta[angle<5]),np.median(delta[angle>12]),observed,(null>=observed).mean())
assert (g[g.clean].designation.nunique()==8) and len(z)==18
pd.DataFrame([dict(n=len(u),jk_median=u.jk.median(),reddening=u.E.median(),
    alternate_reddening=(u.jk.median()-.68)/.4901,ag_gk=ag.median(),
    ag_gaia=u.ag.median(),median_difference=np.median(ag-u.ag),
    near_pairs=sum(angle<5),far_pairs=sum(angle>12),
    near_difference=np.median(delta[angle<5]),far_difference=np.median(delta[angle>12]),
    permutations=len(null),fraction_ge=(null>=observed).mean())]).to_csv(out/'dust_checks.csv',index=False,float_format='%.5f')
