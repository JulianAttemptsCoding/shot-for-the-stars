"""Exploratory MIST comparison. Run after ps.py."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
root=Path(__file__).resolve().parent
out=root/'results'
data=root/'data'
def grid():
    for code,metal in zip(['m0.50','m0.25','p0.00','p0.25'],[-.5,-.25,0,.25]):
        p=np.loadtxt(data/('PanSTARRS'+code+'.cmd'),usecols=[0,1,2,9,11,4,10,12,13,-1])
        n=np.loadtxt(data/('UBVRIplus'+code+'.cmd'),usecols=[0,1,2,14,16,-1])
        assert np.allclose(p[:,[0,1,2,-1]],n[:,[0,1,2,-1]])
        for age in np.unique(p[:,1]):
            if not 6.0<=round(age,2)<=9.5:continue
            mask=(p[:,1]==age)&(p[:,-1]<=1)&(p[:,4]>-2)&(p[:,4]<6)
            if mask.sum()<3:continue
            points=np.c_[p[mask,3:5],n[mask,3:5],p[mask,5:9]]
            # Interpolate along adjacent evolutionary points in the same phase.
            sub=[]
            for j in np.where((np.abs(np.diff(points[:,1]))>.035)&(np.diff(p[mask,0])==1)&(np.diff(p[mask,-1])==0))[0]:
                sub.extend(np.linspace(points[j],points[j+1],int(abs(points[j,1]-points[j+1,1])/.035)+2)[1:-1])
            if sub:points=np.vstack([points,sub])
            yield metal,round(age,2),points

s=pd.read_csv(out/'stars.csv',dtype={'cc_flg':str}).merge(pd.read_csv(out/'ps_seeds.csv'),on='source_id')
s=s[s.clean].sort_values('source_id').reset_index(drop=True)
assert len(s)==17
ir=((s.ph_qual=='AAA')&(s.cc_flg=='000')).values
assert ir.sum()==7
gaia=pd.read_csv(data/'fresh20282.csv')
w=gaia.parallax_error**-2
for bias in [0,1]:
    pl=np.average(gaia.parallax-bias*gaia.tentative_parallax_bias,weights=w)
    print('bias subtraction, parallax, modulus',bias,pl,10-5*np.log10(pl))
dm,e=np.meshgrid(np.arange(12.5,13.61,.1),np.arange(.34,1.121,.02))
dm,e=dm.ravel(),e.ravel()
shift=np.array([3.518,1.971,.7927,.3026])
def coordinates(v):
    return np.stack([(v[...,0]-v[...,1])/.08,v[...,1]/.20],axis=-1)
obs=s[['gm','im','j_m','k_m']].to_numpy()
offset=dm[:,None]+e[:,None]*shift
query=coordinates(obs[None,:,:]-offset[:,None,:])
teff=gaia.set_index('source_id').loc[s.source_id].teff.values
def joint(v):
    return np.concatenate([coordinates(v),np.stack([(v[...,1]-v[...,2])/.12,(v[...,2]-v[...,3])/.12],axis=-1)],axis=-1)
qir=joint(obs[None,ir,:]-offset[:,None,:])
ps=pd.read_csv(data/'ps1_0.csv')
def xyz(ra,dec):
    a,b=np.radians([ra,dec])
    return np.c_[np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)]
tree=cKDTree(xyz(ps.raMean,ps.decMean))
distance,which=tree.query(xyz(s.ra,s.dec))
assert distance.max()*206265<.1
check=ps.iloc[which][[b+'MeanPSFMag' for b in 'rzy']].values
assert (check>0).all()
rows=[]
dust_rows=[]
for metal,age,points in grid():
    pair=np.vstack([points,points-np.r_[np.full(4,2.5*np.log10(2)),0,np.full(3,2.5*np.log10(2))]])
    def nearest(start,end,transform,q):
        return cKDTree(transform(pair[start:end])).query(q)
    ds,ids=nearest(0,len(points),coordinates,query)
    db,idb=nearest(len(points),None,coordinates,query)
    for model in ['single','mixed','joint','infra_shift']:
        if model=='joint':
            ds[:,ir],ids[:,ir]=nearest(0,len(points),joint,qir)
            db[:,ir],idb[:,ir]=nearest(len(points),None,joint,qir)
        trial=offset
        if model=='infra_shift':
            trial=offset.copy()
            trial[:,2:]+=e[:,None]*.20
            alt=joint(obs[None,ir,:]-trial[:,None,:])
            ds[:,ir],ids[:,ir]=nearest(0,len(points),joint,alt)
            db[:,ir],idb[:,ir]=nearest(len(points),None,joint,alt)
        use=(db**2+1<ds**2)&(model!='single')
        idx=np.where(use,idb+len(points),ids)
        raw=np.where(use,db**2+1,ds**2)
        cost=np.minimum(raw,9).sum(axis=1)
        # Hold dust fixed and allow only the near-parallax distance grid.
        for reddening in [.58,.62,.66,.70,.74,.78,.82,.86]:
            subset=(np.abs(dm-12.7)<.101)&np.isclose(e,reddening)
            i=np.argmin(np.where(subset,cost,np.inf))
            fit=pair[idx[i]]
            terr=np.median(abs(10**fit[:,4]-teff))
            dust_rows.append([model,metal,age,round(dm[i],2),reddening,cost[i],(raw[i]>=9).sum(),use[i].sum(),terr])
        for modulus in np.unique(dm):
            i=np.argmin(np.where(dm==modulus,cost,np.inf))
            fit=pair[idx[i]]
            residual=obs[ir,2:]-fit[ir,2:4]-trial[i,2:]
            err=np.median(abs(residual),axis=0)
            terr=np.median(abs(10**fit[:,4]-teff))
            hold=check-fit[:,5:8]-dm[i]-e[i]*np.array([2.617,1.549,1.263])
            rows.append([model,metal,age,round(modulus,2),round(e[i],2),cost[i],(raw[i]>=9).sum(),use[i].sum(),*err,terr,np.median(abs(hold))])
cols='model feh log_age dm reddening loss capped binary J_MAE_median K_MAE_median T_MAE_median rzy_median_abs'.split()
a=pd.DataFrame(rows,columns=cols)
a['branch']=np.where(a.log_age<7.5,'young','older')
def best(df,by):
    return df.loc[df.groupby(by).loss.idxmin()].sort_values(by)
profiles=pd.DataFrame(dust_rows,columns='model feh log_age dm reddening loss capped binary median_temp_error'.split())
profiles['branch']=np.where(profiles.log_age<7.5,'young','older')
dust=best(profiles,['model','branch','reddening'])
dust.to_csv(out/'iso_dust.csv',index=False,float_format='%.4f')
t=best(a,['model','branch','dm'])
t.to_csv(out/'iso_distance.csv',index=False,float_format='%.4f')
u=best(a,['model','branch','feh'])
u.to_csv(out/'iso_metal.csv',index=False,float_format='%.4f')
print(best(a,['model','branch']).round(3).to_string(index=False))
print(t[(t.model=='joint')&t.dm.isin([12.7,13.2])].round(3).to_string(index=False))

# Refit an identical reduced grid to G-matched samples near the centre.
field=pd.read_csv(data/'deep20282.csv')
points=xyz(field.ra,field.dec)
r=np.linalg.norm(points-xyz([gaia.ra.median()],[gaia.dec.median()]),axis=1)*3437.747
dist,k=tree.query(points,k=2)
g,i=[ps[b+'MeanPSFMag'].values[k[:,0]] for b in 'gi']
ok=(r<9)&(dist[:,0]*206265<.1)&(dist[:,1]*206265>1)&(field.ruwe<1.45)&(g>14)&(i>14)&~field.source_id.isin(gaia.source_id)
for band in 'gi':
    err=ps[band+'MeanPSFMagErr'].values[k[:,0]]
    ok&=(err>0)&(err<.08)
field=field.assign(gm=g,im=i)[ok].sort_values('source_id')
pools=[np.flatnonzero(abs(field.phot_g_mean_mag.to_numpy()-mag)<.2) for mag in s.phot_g_mean_mag]
rng=np.random.default_rng(15903)
samples=[]
for _ in range(500):
    selected=set()
    for j in np.argsort(list(map(len,pools))):
        selected.add(int(rng.choice(sorted(set(pools[j])-selected))))
    samples.append(sorted(selected))
indices=np.vstack([np.arange(17),np.array(samples)+17])
stars=np.vstack([obs[:,:2],field[['gm','im']].values])
sub=offset[np.isin(dm.round(2),[12.5,12.8,13.2,13.5])&((e*100).round()%4==2),:2]
unique,reverse=np.unique(indices.ravel(),return_inverse=True)
indices=reverse.reshape(indices.shape)
stars=stars[unique]
query=coordinates(stars[None,:,:]-sub[:,None,:])
minimum=np.full(len(indices),np.inf)
for metal,age,points in grid():
    if round(age*100)%10:continue
    two=coordinates(points)
    ds=cKDTree(two).query(query)[0]
    db=cKDTree(two-[0,2.5*np.log10(2)/.20]).query(query)[0]
    loss=np.minimum(np.minimum(ds**2,db**2+1),9)
    minimum=np.minimum(minimum,loss[:,indices].sum(axis=-1).min(axis=0))
result=pd.DataFrame([[len(field),len(samples),minimum[0],np.median(minimum[1:]),minimum[1:].min(),sum(minimum[1:]<=minimum[0])]],columns='pool draws observed median_control minimum_control count_le'.split())
print(result.to_string(index=False))
result.to_csv(out/'iso_control.csv',index=False,float_format='%.4f')

assert result.observed.iloc[0]<result.minimum_control.iloc[0]
