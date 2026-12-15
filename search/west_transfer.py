"""Check the parallax shortlist in separate Pan-STARRS photometry."""
from west_members import sample,sky,root,folder
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from astropy.coordinates import SkyCoord
p=pd.read_csv(folder/'pan_wide.csv')
cat=SkyCoord(p.raMean,p.decMean,unit='deg')
d=sample()
d=d[(d.r<=24.5)&(d.phot_g_mean_mag<18.5)].copy()
idx,r,_=sky(d).match_to_catalog_sky(cat)
sep=sky(d).match_to_catalog_sky(cat,nthneighbor=2)[1]
ok=(r.arcsec<.2)&(sep.arcsec>1)
for b in 'gi':
    d[b]=p[b+'MeanPSFMag'].values[idx]
    ok&=(d[b].values>14)&(p[b+'MeanPSFMagErr'].values[idx]>.00001)&(p[b+'MeanPSFMagErr'].values[idx]<.08)
d=d[ok]
t=d.merge(pd.read_csv(root/'west_shortlist.csv')[['source_id','region']],on='source_id').sort_values('source_id').reset_index(drop=True)
field=d[(d.pm.between(.21,.49))&(abs(d.pl-.341)<.18)].reset_index(drop=True)
df=pd.concat([t,field],ignore_index=True)
rng=np.random.default_rng(83922)
ctrl=[]
tight=[]
for row in t.itertuples():
    metric=((field.phot_g_mean_mag-row.phot_g_mean_mag)/.35)**2+((field.pl-row.pl)/.08)**2+(np.log(field.parallax_error/row.parallax_error)/.5)**2
    near=metric+((field.pm-.16)/.1)**2+((field.ag-row.ag)/.35)**2
    tight.append(rng.choice(near.dropna().nsmallest(20).index.to_numpy()+len(t),5000))
    ctrl.append(rng.choice(metric.nsmallest(20).index.to_numpy()+len(t),5000))
ctrl=np.array(ctrl)
tight=np.array(tight)
orig=t.group.isin(['35447','91779']).values
e=np.arange(.2,.81,.01)
v=np.stack([(df.g.values-df.i.values-e[:,None]*(3.518-1.971))/.08,(df.i.values-12.35-e[:,None]*1.971)/.22],axis=-1)
results=[]
for code,metal in zip(['m0.50','m0.25','p0.00','p0.25'],[-.5,-.25,0,.25]):
    grid=np.loadtxt(root.parent/'cassiopeia/data'/('PanSTARRS'+code+'.cmd'),usecols=[1,9,11,-1])
    for age in [7.45,7.65,7.85,8.15,8.5,9.0]:
        a=grid[np.isclose(grid[:,0],age)&(grid[:,-1]<=1)]
        points=np.c_[(a[:,1]-a[:,2])/.08,a[:,2]/.22]
        tr=cKDTree(points)
        for train,target in [('35447','91779'),('91779','35447'),('peaks','between')]:
            ix=np.flatnonzero((t.region!='between') if train=='peaks' else (t.region==train))
            hold=np.flatnonzero(t.region==target)
            def residual(q):
                single=tr.query(q)[0]
                binary=tr.query(q+[0,.7526/.22])[0]
                return -2*np.log(.75*np.exp(-single**2/2)+.25*np.exp(-binary**2/2)+np.exp(-8))
            score=residual(v[:,ix]).mean(axis=1)
            j=np.argmin(score)
            loss=residual(v[j])
            actual=loss[hold].mean()
            null=loss[ctrl[hold]].mean(axis=0)
            null2=loss[tight[hold]].mean(axis=0)
            other=hold[~orig[hold]]
            extra=sum(loss[tight[other]].mean(axis=0)<=loss[other].mean())
            results.append([train,target,len(ix),len(hold),metal,age,e[j],score[j],actual,np.median(null),sum(null<=actual),len(null),sum(null2<=actual),len(other),extra])
out=pd.DataFrame(results,columns='training held n_train n_test metal log_age reddening score test_score expected count_le trials tight_le n_extra extra_le'.split())
out.to_csv(root/'west_transfer.csv',index=False,float_format='%.6f')
print(out.loc[out.groupby('training').score.idxmin()].round(3).to_string(index=False))
print(out[(out.metal==0)&(out.log_age==7.85)].round(3).to_string(index=False))
