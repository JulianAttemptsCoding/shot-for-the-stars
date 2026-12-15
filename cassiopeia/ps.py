from verify import g,read,xyz,sep,centre,out,ra,dec,pl
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import theilslopes
tiles=[read(f'ps1_{j}') for j in range(9)]
assert all(0<len(t)<100000 and t.objID.is_unique for t in tiles)
p=pd.concat(tiles,ignore_index=True).drop_duplicates('objID').rename(columns={'raMean':'ra','decMean':'dec'})
p['r']=sep(p,centre)
assert len(p)>150000 and p.objID.is_unique
d=g[(g.r<50)&(g.phot_g_mean_mag<20.5)].copy()
dist,k=cKDTree(xyz(p)).query(xyz(d),k=2)
d['sep']=np.degrees(dist[:,0])*3600
d['second']=np.degrees(dist[:,1])*3600
for b in 'grizy':
    x=p[b+'MeanPSFMag'].values[k[:,0]]
    e=p[b+'MeanPSFMagErr'].values[k[:,0]]
    d[b+'m']=np.where((x>14)&(e>0)&(e<.08)&(d.sep<.65)&(d.second>1),x,np.nan)
d['gi']=d.gm-d.im
d['rz']=d.rm-d.zm
bright=d.orig&(d.sep<.1)
m=d[bright].dropna(subset=['gi','im'])
a,b,*_=theilslopes(m.gi,m.im,method='joint')
d['res']=d.gi-(a*d.im+b)
d['clean']=d.res.notna()&(d.sep<.1)
f=d[(d.phot_g_mean_mag>=18.5)&d.clean]
print('seeds',len(m),a,b,m.im.min(),m.im.max(),d.loc[bright,'res'].abs().median())

from verify import grid
assert len(m)==17
d.loc[d.orig,['source_id','sep','second','gm','im','gi','res','clean']].sort_values('source_id').to_csv(out/'ps_seeds.csv',index=False,float_format='%.6f')
controls=xyz(pd.DataFrame({'ra':ra+grid[:,0]/60/np.cos(np.radians(dec)), 'dec':dec+grid[:,1]/60}))
controls=controls[np.linalg.norm(controls-centre,axis=1)<2*np.sin(np.radians(40/60)/2)]
rows=[]
for group,v in [('faint',f),('upper',f[f.phot_g_mean_mag<19.5]),('lower',f[f.phot_g_mean_mag>=19.5])]:
    for cut in [1.5,2,2.5,3,'side']:
        h=v[v.z.between(3.5,6)] if cut=='side' else v[v.z<cut]
        for width in [.1,.2,99]:
            u=h[h.res.abs()<width]
            tree=cKDTree(xyz(u))
            for r in [3,6,9]:
                n=(u.r<r).sum()
                c=tree.query_ball_point(controls,2*np.sin(np.radians(r/60)/2),return_length=True)
                rows.append([group,cut,width,r,n,u.r.between(12,28).sum()*r*r/640,c.mean(),c.std(),c.max(),(c>=n).mean(),len(c)])
a=pd.DataFrame(rows,columns='group cut width radius n expected mean sd maximum fraction_ge controls'.split())
a.to_csv(out/'ps_controls.csv',index=False,float_format='%.5f')
print(a[(a.group=='faint')&(a.radius==6)].round(3).to_string(index=False))
pair=read('pair').sort_values('source_id')
pos=xyz(pair)
assert set(pair.source_id)<=set(read('pair3').source_id)
flux=10**(-.4*pair.phot_g_mean_mag.to_numpy())
centroid=np.average(pos,axis=0,weights=flux)
dis,idx=cKDTree(xyz(p)).query(centroid)
print('pair separation, centroid residual (arcsec), G, i',*np.degrees([np.linalg.norm(pos[0]-pos[1]),dis])*3600,-2.5*np.log10(flux.sum()),p.iloc[idx].iMeanPSFMag)

# Smooth filters, including a version that uses no external photometry
from scipy.sparse import csr_matrix
v=d[d.phot_g_mean_mag>=18.5].copy()
zpl=(v.parallax-pl)/np.hypot(.02,v.parallax_error)
w=np.exp(-.5*(v.t**2+zpl**2)).to_numpy()
spatial=cKDTree(np.vstack([centre,controls])).sparse_distance_matrix(cKDTree(xyz(v)),2*np.sin(np.radians(9/60)/2),output_type='coo_matrix')
radii=np.degrees(2*np.arcsin(spatial.data/2))*60
scores=[]
for width in [0,.1,.2]:
    weights=w if width==0 else w*np.where(v.clean,np.exp(-.5*(v.res/width)**2),0)
    for scale in [2,4,6]:
        for method in ['flat','gaussian']:
            vals=(radii<=scale).astype(float) if method=='flat' else np.exp(-.5*(radii/scale)**2)
            total=csr_matrix((vals,(spatial.row,spatial.col)),shape=spatial.shape)@weights
            n=total[0]
            c=total[1:]
            scores.append([width,scale,method,n,c.mean(),c.std(),(c>=n).mean()])
scores=pd.DataFrame(scores,columns='width scale method score control_mean control_sd fraction_ge'.split())
scores.to_csv(out/'ps_weights.csv',index=False,float_format='%.5f')
print(scores.round(3).to_string(index=False))
# Conditional on N detectable additional stars in a 6 arcmin disk
rng=np.random.default_rng(20261215)
d6=csr_matrix(((radii<=6).astype(float),(spatial.row,spatial.col)),shape=spatial.shape)@w
null=d6[1:]
trials=50000
noise=rng.choice(null,size=trials)
rows=[]
for scale in [1,1.5,2]:
    sim=noise.copy()
    for j in range(1,81):
        sim+=np.exp(-.5*scale**2*rng.chisquare(3,size=trials))
        rows.append([scale,j,(sim<=d6[0]).mean(),(sim>np.quantile(null,.95)).mean()])
power=pd.DataFrame(rows,columns='scale added fraction_le_observed fraction_above_control_p95'.split())
power.to_csv(out/'sensitivity.csv',index=False,float_format='%.5f')
print('first lower tail <5%',power[power.fraction_le_observed<.05].groupby('scale').added.min().to_dict())
# Compare 17-star colour scatter at fixed i, allowing each draw its own linear slope.
draws=5000
x=m.im.to_numpy()
ix,jx=np.triu_indices(len(x),1)
# Match approximate i magnitude, then refit each draw at its actual magnitudes.
def scatter(X,Y):
    slopes=np.nanmedian((Y[:,ix]-Y[:,jx])/np.where(X[:,ix]!=X[:,jx],X[:,ix]-X[:,jx],np.nan),axis=1)
    res=Y-slopes[:,None]*X
    return np.median(abs(res-np.median(res,axis=1)[:,None]),axis=1)
observed=scatter(x[None,:],m.gi.to_numpy()[None,:])[0]
rows=[]
for region,mask in [('wide',d.r.between(12,40)),('local',d.r<9)]:
  for match in ['im','phot_g_mean_mag']:
    for maxz in [99,5,3]:
        field=d[d.clean&mask&~d.orig&(d.z<maxz)].sort_values('source_id')
        pools=[np.flatnonzero(abs(field[match].to_numpy()-mag)<.2) for mag in m[match]]
        if min(map(len,pools))<5:continue
        # Assign rarest first to avoid drawing any star twice within a replicate
        ids=np.full((draws,len(x)),-1)
        for j in np.argsort(list(map(len,pools))):
            free=np.arange(draws)
            for _ in range(100):
                proposed=rng.choice(pools[j],size=len(free))
                ok=~(ids[free]==proposed[:,None]).any(axis=1)
                ids[free[ok],j]=proposed[ok]
                free=free[~ok]
                if not len(free):break
        assert (ids>=0).all()
        stats=scatter(field.im.to_numpy()[ids],field.gi.to_numpy()[ids])
        rows.append([region,match,maxz,min(map(len,pools)),observed,np.median(stats),(stats<=observed).sum(),draws])
tab=pd.DataFrame(rows,columns='region match cut smallest_pool observed_MAD median_control_MAD count_le draws'.split())
tab.to_csv(out/'ps_scatter.csv',index=False,float_format='%.6f')
print(tab.to_string(index=False))
assert (d6[0]>10) and (d6[0]<10.1) and dis*206265<.03
