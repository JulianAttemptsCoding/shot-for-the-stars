from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
base=Path(__file__).resolve().parent
out=base/'results'
d=pd.read_csv(base/'data/faint.csv').sort_values('source_id').reset_index(drop=True)
s=pd.read_csv(base/'data/fresh20282.csv')
ra,dec=s.ra.median(),s.dec.median()
def vectors(ra,dec):
    a,b=np.deg2rad([ra,dec])
    return np.c_[np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)]
centre=vectors([ra],[dec])
d['r']=np.rad2deg(2*np.arcsin(np.linalg.norm(vectors(d.ra,d.dec)-centre,axis=1)/2))*60
mag=d.phot_g_mean_mag
d['ok']=(d.ruwe<1.45)&d.tentative_parallax_bias.notna()&d.pmra_pmdec_corr.notna()
assert len(d)<190000 and d.source_id.is_unique and d.r.max()<31.21
bins=[18.5,19,19.5,20,20.5,20.75,21,21.5,100]
rows=[]
for lo,hi in zip(bins,bins[1:]):
    part=d[(mag>=lo)&(mag<hi)]
    for area,subset in [('centre',part[part.r<6]),('control',part[part.r.between(12,28)]),('all',part)]:
        rows.append([lo,hi,area,len(subset),subset.pmra.count(),subset.ok.sum(),subset.phot_g_mean_flux_over_error.dropna().median() if subset.phot_g_mean_flux_over_error.notna().any() else np.nan,subset.visibility_periods_used.median(),subset.pmra_error.median(),subset.parallax_error.median()])
pd.DataFrame(rows,columns='lower upper area n solved usable g_snr visibility pmra_error plx_error'.split()).to_csv(out/'faint_quality.csv',index=False,float_format='%.5f')
d=d[d.ok].copy()
err=d[['pmra_error','pmdec_error','parallax_error']].to_numpy()
cov=np.tile(np.eye(3),(len(d),1,1))
for i,j,field in [(0,1,'pmra_pmdec_corr'),(0,2,'parallax_pmra_corr'),(1,2,'parallax_pmdec_corr')]:
    cov[:,i,j]=cov[:,j,i]=d[field]
cov=cov*err[:,:,None]*err[:,None,:]+np.diag(np.square([.05,.05,.02]))
mean=[s.pmra.median(),s.pmdec.median(),np.average(s.parallax-s.tentative_parallax_bias,weights=s.parallax_error**-2)]
observations=np.c_[d.pmra,d.pmdec,d.parallax-d.tentative_parallax_bias]
def weight(target):
    diff=observations-target
    standard=np.linalg.solve(np.linalg.cholesky(cov),diff[:,:,None])[:,:,0]
    return np.exp(-.5*np.sum(standard**2,axis=1))
d['weight']=weight(mean)
d['side']=np.mean([weight(np.array(mean)+[np.cos(a),np.sin(a),0]) for a in np.arange(8)*np.pi/4],axis=0)
d['hit']=d.weight>np.exp(-.5*2.5**2)
assert np.isfinite(d.weight).all()
# Centre spacing is one arcminute. Overlapping comparisons are dependent.
x,y=np.mgrid[-25:26,-25:26]
ok=(np.hypot(x,y)>=12)&(np.hypot(x,y)<=24)
points=vectors(ra+x[ok]/60/np.cos(np.deg2rad(dec)),dec+y[ok]/60)
def screens(sub,radius):
    tree=cKDTree(vectors(sub.ra,sub.dec))
    m=cKDTree(np.vstack([centre,points])).sparse_distance_matrix(tree,2*np.sin(np.deg2rad(radius/60)/2),output_type='coo_matrix')
    m.data[:]=1
    return m.tocsr()
rows=[]
for lo,hi in [(20.5,21),(20.5,20.75),(20.75,21),(21,21.5),(18.5,19.5),(19.5,20.5)]:
    u=d[(d.phot_g_mean_mag>=lo)&(d.phot_g_mean_mag<hi)]
    for r in [3,6]:
        m=screens(u,r)
        w=m@u.weight.values
        n=m@np.ones(len(u))
        h=m@u.hit.astype(float).values
        contrast=m@(u.weight-u.side).values
        for metric,v in [('usable',n),('score',w),('count',h),('fraction',w/n),('difference',contrast)]:
            rows.append([lo,hi,r,metric,v[0],v[1:].mean(),v[1:].std(),(v[1:]>=v[0]).mean(),len(points)])
a=pd.DataFrame(rows,columns='lo hi radius metric observed mean sd fraction_ge n_controls'.split())
a.to_csv(out/'faint_controls.csv',index=False,float_format='%.6f')
# Control for the observed precision gradient using other stars at similar depth.
test=d[(d.phot_g_mean_mag>=20.5)&(d.phot_g_mean_mag<21)]
local=test[test.r<6]
ref=test[test.r.between(12,28)].reset_index(drop=True)
rng=np.random.default_rng(151215)
rows=[]
for model in ['G','precision','depth']:
    def features(frame):
        data=[frame.phot_g_mean_mag/.06]
        if model!='G':
            data.extend([np.log(frame.pmra_error)/.18,np.log(frame.pmdec_error)/.18,np.log(frame.parallax_error)/.18])
        if model=='depth':
            data.extend([frame.visibility_periods_used/5,np.log(frame.phot_g_mean_flux_over_error)/.25])
        return np.stack(data,axis=1)
    if model=='depth':
        local=local[local.phot_g_mean_flux_over_error>0]
        ref=ref[ref.phot_g_mean_flux_over_error>0]
        print('depth counts',len(local),len(ref))
    _,idx=cKDTree(features(ref)).query(features(local),k=64)
    for metric in ['score','difference']:
        def values(frame):
            return (frame.weight-(frame.side if metric=='difference' else 0)).to_numpy()
        pool=values(ref)[idx]
        observed=values(local)
        draws=np.empty((5000,len(local)),dtype='float32')
        for i in range(0,len(draws),250):
            draws[i:i+250]=pool[np.arange(len(local)),rng.integers(64,size=(250,len(local)))]
        for lo,hi in [(20.5,21),(20.5,20.75),(20.75,21)]:
            for radius in [3,6]:
                select=(local.r<radius)&(local.phot_g_mean_mag>=lo)&(local.phot_g_mean_mag<hi)
                sims=draws[:,select].sum(axis=1)
                obs=observed[select].sum()
                rows.append([model,metric,lo,hi,radius,obs,sims.mean(),sims.std(),(sims>=obs).mean()])
a=pd.DataFrame(rows,columns='matching metric lo hi radius observed mean sd fraction_ge'.split())
a.to_csv(out/'faint_depth.csv',index=False,float_format='%.6f')

# Exclude neighbours within 12 arcminutes when predicting each star's background.
# Every 6 arcmin circle therefore excludes itself from its training data.
test=test[test.phot_g_mean_flux_over_error>0].reset_index(drop=True)
xy=vectors(test.ra,test.dec)
features_all=features(test)
values_all=np.c_[test.weight,test.weight-test.side]
rows=[]
for k in [32,64,128]:
    ix=cKDTree(features_all).query(features_all,k=k*3)[1]
    outside=np.sum((xy[:,None,:]-xy[ix])**2,axis=2)>(2*np.sin(np.deg2rad(12/60)/2))**2
    valid=outside.sum(axis=1)>=k
    selected=np.empty((len(test),k),dtype=int)
    selected[valid]=ix[valid[:,None]&outside&(outside.cumsum(axis=1)<=k)].reshape(-1,k)
    for i in np.flatnonzero(~valid):
        candidates=np.flatnonzero(np.linalg.norm(xy-xy[i],axis=1)>2*np.sin(np.deg2rad(12/60)/2))
        selected[i]=candidates[np.argsort(np.linalg.norm(features_all[candidates]-features_all[i],axis=1))[:k]]
    residual=values_all-values_all[selected].mean(axis=1)
    if k==64:res64=residual.copy()
    for lo,hi in [(20.5,21),(20.5,20.75),(20.75,21)]:
        subset=(test.phot_g_mean_mag>=lo)&(test.phot_g_mean_mag<hi)
        for radius in [3,6]:
            m=screens(test[subset],radius)
            for i,metric in enumerate(['score','difference']):
                y=m@residual[subset,i]
                rows.append([k,metric,lo,hi,radius,y[0],y[1:].mean(),y[1:].std(),(y[1:]>=y[0]).mean()])
a=pd.DataFrame(rows,columns='k metric lo hi radius excess control_mean control_sd fraction_ge'.split())
a.to_csv(out/'faint_spatial.csv',index=False,float_format='%.6f')

# Predict PS1 r-i and i-z from both bright-star solutions, without refitting.
ps=pd.concat([pd.read_csv(base/f'data/ps1_{j}.csv') for j in range(9)],ignore_index=True).drop_duplicates('objID')
dist,j=cKDTree(vectors(ps.raMean,ps.decMean)).query(xy,k=2)
near=ps.iloc[j[:,0]]
phot=near[[b+'MeanPSFMag' for b in 'riz']].values
err=near[[b+'MeanPSFMagErr' for b in 'riz']].values
good=(dist[:,0]*206265<.4)&(dist[:,1]*206265>1)&(phot>14).all(axis=1)&((err>0)&(err<.1)).all(axis=1)
tracks=pd.read_csv(out/'iso_distance.csv')
cmd=np.loadtxt(base/'data/PanSTARRSp0.25.cmd',usecols=[1,10,11,12,-1])
rows=[]
for model,branch in [('mixed','older'),('joint','young')]:
    fit=tracks[(tracks.model==model)&(tracks.branch==branch)&(tracks.dm==12.7)].iloc[0]
    assert fit.feh==.25
    mask=np.isclose(cmd[:,0],fit.log_age)&(cmd[:,-1]<=1)&(cmd[:,2]>1)&(cmd[:,2]<9)
    track=cmd[mask,1:4]+fit.dm+fit.reddening*np.array([2.617,1.971,1.549])
    def coords(y):
        return np.c_[y[:,1]/.20,(y[:,0]-y[:,1])/.10,(y[:,1]-y[:,2])/.10]
    separation=cKDTree(coords(np.vstack([track,track-.7526]))).query(coords(phot))[0]
    for tag,sel in [('usable',good),('consistent',good&(separation<2)),('other',good&(separation>=2)),('missing',~good)]:
        for lo,hi in [(20.5,21),(20.5,20.75),(20.75,21)]:
            mask=sel&(test.phot_g_mean_mag>=lo)&(test.phot_g_mean_mag<hi)
            m=screens(test[mask],6)
            total=m@np.ones(mask.sum())
            score=m@test.weight[mask].values
            cross=m@res64[mask,0]
            rows.append([branch,tag,lo,hi,total[0],total[1:].mean(),score[0],score[1:].mean(),cross[0],cross[1:].mean(),(cross[1:]>=cross[0]).mean()])
colors=pd.DataFrame(rows,columns='model group lo hi n mean_n score mean_score adjusted mean_adjusted fraction_ge'.split())
colors.to_csv(out/'faint_colours.csv',index=False,float_format='%.6f')

brall=pd.read_csv(base/'data/companions.csv').sort_values('source_id').reset_index(drop=True)
br=brall
br=br[br.phot_g_mean_mag<18.5].reset_index(drop=True)
bright=pd.read_csv(out/'bright.csv').sort_values('source_id').reset_index(drop=True)
def tangent(v):
    return np.c_[(v.ra-ra)*np.cos(np.deg2rad(dec)),v.dec-dec]*3600
ft=cKDTree(tangent(test))
bxy=tangent(bright)
dist,j=cKDTree(vectors(bright.ra,bright.dec)).query(xy)
dist=dist*206265
ix=(dist<12)
pair=test.loc[ix,['source_id','r','phot_g_mean_mag','pmra','pmdec','parallax','pmra_error','pmdec_error','parallax_error','weight','visibility_periods_used']].copy()
pair['primary']=bright.source_id.values[j[ix]]
pair['sep']=dist[ix]
pair=pair.merge(brall[['source_id','astrometry_origin','ipd_frac_multi_peak','blended','unreliable_astrometry','phot_g_n_obs']],on='source_id')
pair=pair.sort_values('sep')

# Rigid rotations around the original cluster centre
angles=np.linspace(0,2*np.pi,3600,endpoint=False)
ax,ay=bxy.T
xrot=np.cos(angles)[:,None]*ax-np.sin(angles)[:,None]*ay
yrot=np.sin(angles)[:,None]*ax+np.cos(angles)[:,None]*ay
matrix=cKDTree(np.c_[xrot.ravel(),yrot.ravel()]).sparse_distance_matrix(ft,12,output_type='coo_matrix')
# Compare unique faint sources. Include other bright field stars as a control for blending.
old=pd.read_csv(base/'data/pairs_dr3.csv')
dist3,k3=cKDTree(vectors(old.ra,old.dec)).query(xy[ix][np.argsort(dist[ix])])
oldrows=old.iloc[k3]
pair['dr3_offset']=dist3*206265
pair['dr3_same_id']=pair.source_id.values==oldrows.source_id.values
for field in ['pmra','pmdec','pmra_error','pmdec_error','phot_g_mean_mag']:
    pair['dr3_'+field]=np.where(pair.dr3_offset<.5,oldrows[field],np.nan)
pair.to_csv(out/'close_sources.csv',index=False,float_format='%.6f')

rng=np.random.default_rng(202615)
control=br[(br.ruwe<1.45)&(np.linalg.norm(tangent(br),axis=1)>9*60)&(np.linalg.norm(tangent(br),axis=1)<25*60)]
def draws(pri):
    pools=[np.flatnonzero(abs(control.phot_g_mean_mag.values-g)<.25) for g in pri.phot_g_mean_mag]
    chosen=np.full((5000,len(pri)),-1)
    for j in np.argsort(list(map(len,pools))):
        missing=np.arange(len(chosen))
        for _ in range(100):
            new=rng.choice(pools[j],len(missing))
            ok=~(chosen[missing]==new[:,None]).any(axis=1)
            chosen[missing[ok],j]=new[ok]
            missing=missing[~ok]
            if not len(missing):break
    assert (chosen>=0).all()
    return np.vstack([tangent(pri),tangent(control)[chosen].reshape(-1,2)])
rows=[]
def unique_test(name,mat,n,primaries,sample):
    group=mat.row//primaries
    code=group.astype('int64')*len(sample)+mat.col
    order=np.argsort(mat.data)
    _,first=np.unique(code[order],return_index=True)
    take=order[first]
    for cut in [3,5,8,12]:
        valid=take[mat.data[take]<cut]
        val=sample.weight.values[mat.col[valid]]
        for metric,ws in [('count',np.ones(len(valid))),('score',val),('above_0.3',val>.3)]:
            y=np.bincount(group[valid],weights=ws,minlength=n)
            rows.append([name,cut,metric,y[0],y[1:].mean(),(y[1:]>=y[0]-1e-9).mean(),n-1])
unique_test('rotate',matrix,len(angles),len(bright),test)
for group,pri in [('all',bright),('seeds',bright[bright.orig])]:
    coord=draws(pri)
    for name,sample in [('deep',test),('intermediate',d[d.phot_g_mean_mag<20.5]),('deep_clean',test[test.source_id.isin(brall.query("unreliable_astrometry==False").source_id)])]:
        mat=cKDTree(coord).sparse_distance_matrix(cKDTree(tangent(sample)),12,output_type='coo_matrix')
        unique_test(group+'_'+name,mat,5001,len(pri),sample)
# Translate all primaries together. Keep the local density pattern and use unique sources.
rng=np.random.default_rng(1253384)
theta=rng.uniform(0,2*np.pi,10000)
rr=np.sqrt(rng.uniform(20**2,120**2,size=10000))
delta=np.vstack([[0,0],np.c_[rr*np.cos(theta),rr*np.sin(theta)]])
pts=(bxy[None,:,:]+delta[:,None,:]).reshape(-1,2)
mt=cKDTree(pts).sparse_distance_matrix(ft,12,output_type='coo_matrix')
unique_test('shift',mt,len(delta),len(bright),test)
res=pd.DataFrame(rows,columns='control radius metric observed expected fraction_ge trials'.split())
res.to_csv(out/'pair_tests.csv',index=False,float_format='%.6f')

# Condition on observed separations and quality, then shuffle weights locally.
def shuffle(sample,label):
    usable=sample[sample.phot_g_mean_flux_over_error>0].reset_index(drop=True)
    v=vectors(usable.ra,usable.dec)
    primary_dist=cKDTree(vectors(bright.ra,bright.dec)).query(v)[0]*206265
    other_dist=cKDTree(vectors(br.ra,br.dec)).query(v)[0]*206265
    targets=np.flatnonzero(primary_dist<12)
    pool=np.flatnonzero((primary_dist>=12)&(usable.r<15))
    data=np.column_stack([features(usable),np.log1p(other_dist)/.35])
    j=cKDTree(data[pool]).query(data[targets],k=64)[1]
    ref=usable.weight.values[pool[j]]
    draws=ref[np.arange(len(targets)),rng.integers(0,64,size=(10000,len(targets)))]
    observed=usable.weight.values[targets]
    for cut in [3,5,8,12]:
        keep=primary_dist[targets]<cut
        score=observed[keep].sum()
        sims=draws[:,keep].sum(axis=1)
        checks.append([label,cut,keep.sum(),score,sims.mean(),(sims>=score).mean()])
checks=[]
shuffle(test,'deep')
shuffle(test[test.source_id.isin(brall.query('unreliable_astrometry==False').source_id)],'clean')
shuffle(d[d.phot_g_mean_mag<20.5],'intermediate')
tbl=pd.DataFrame(checks,columns='group radius n score expected fraction_ge'.split())
tbl.to_csv(out/'conditional_pairs.csv',index=False,float_format='%.6f')

# Inspect potential confusion and dependence on any single primary.
ids=test.source_id.isin(pair.loc[(pair.sep<8)&(pair.weight>.3),'source_id']).to_numpy()
i=np.flatnonzero(ids)
nearest=cKDTree(vectors(br.ra,br.dec)).query(xy[i],k=2)
details=test.loc[i,['source_id','ra','dec','phot_g_mean_mag','bp_rp','weight']].copy()
details['primary']=bright.source_id.values[j[i]]
details['primary_G']=bright.phot_g_mean_mag.values[j[i]]
details['seed']=bright.orig.values[j[i]]
details['arcsec']=dist[i]
details['nearest_G18']=br.source_id.values[nearest[1][:,0]]
details['other_sep']=np.where(details.primary==details.nearest_G18,nearest[0][:,1],nearest[0][:,0])*206265
details['clean_riz']=good[i]
for n,band in enumerate('riz'):
    details[band+'_ps1']=np.where(good[i],phot[i,n],np.nan)
details=details.sort_values('arcsec')
details.to_csv(out/'pair_candidates.csv',index=False,float_format='%.7f')

assert len(pair[pair.sep<8])==7 and len(details)==5
# Calibrate the largest standardized score across the settings tried below.
# This does not account for choosing the pair hypothesis after inspecting the field.
def trial_matrix(coords,n):
    summary=[]
    fflags=brall[brall.unreliable_astrometry==False].source_id
    for tag,sample in [('full',test),('clean',test[test.source_id.isin(fflags)]),('intermediate',d[d.phot_g_mean_mag<20.5])]:
        mat=cKDTree(coords).sparse_distance_matrix(cKDTree(tangent(sample)),12,output_type='coo_matrix')
        for group,keep in [('all',np.ones(len(mat.row),dtype=bool)),('seed',bright.orig.to_numpy()[mat.row%len(bright)])]:
            subset=np.flatnonzero(keep)
            order=subset[np.argsort(mat.data[subset])]
            code=(mat.row[order]//len(bright)).astype('int64')*len(sample)+mat.col[order]
            _,first=np.unique(code,return_index=True)
            take=order[first]
            for rmax in [3,5,8,12]:
                take2=take[mat.data[take]<rmax]
                wt=sample.weight.values[mat.col[take2]]
                row=mat.row[take2]//len(bright)
                for label,w in [('count',np.ones(len(wt))),('sum',wt),('threshold',wt>.3)]:
                    totals=np.bincount(row,weights=w,minlength=n)
                    if totals.std()>0:summary.append((totals-totals.mean())/totals.std())
    matrix_all=np.column_stack(summary)
    top=matrix_all.max(axis=1)
    return [len(summary),n-1,top[0],(top[1:]>=top[0]-1e-9).mean()]
totals=pd.DataFrame([['rotation',*trial_matrix(np.c_[xrot.ravel(),yrot.ravel()],len(angles))],['shift',*trial_matrix(pts,len(delta))]],columns='method settings trials max_standardized fraction_ge'.split())
totals.to_csv(out/'pair_trials.csv',index=False,float_format='%.6f')
