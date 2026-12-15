"""Recompute projected pairs using Astropy and match control primaries on astrometry."""
from pathlib import Path
import pandas as pd
import numpy as np
from astropy.coordinates import SkyCoord, search_around_sky
from astropy import units as u
from scipy.spatial import cKDTree
root=Path(__file__).resolve().parent
out=root/'results'
data=root/'data'
def sky(d):
    return SkyCoord(d.ra.to_numpy(),d.dec.to_numpy(),unit='deg')
b=pd.read_csv(data/'companions.csv').sort_values('source_id')
f=pd.read_csv(data/'faint.csv').sort_values('source_id')
s=pd.read_csv(data/'fresh20282.csv')
c=SkyCoord(s.ra.median(),s.dec.median(),unit='deg')
b['r']=c.separation(sky(b)).arcmin
bright=pd.read_csv(out/'bright.csv')
flag=b[b.unreliable_astrometry==False].source_id
def astrom(v):
    return np.c_[v.pmra,v.pmdec,v.parallax-v.tentative_parallax_bias]
b=b[(b.ruwe<1.45)&(b.phot_g_mean_mag<18.5)&b.tentative_parallax_bias.notna()&(b.r<29)].reset_index(drop=True)
m=b.source_id.isin(bright.source_id).values
assert m.sum()==24
f=f[(f.ruwe<1.45)&f.tentative_parallax_bias.notna()&f.pmra_pmdec_corr.notna()&(f.phot_g_mean_flux_over_error>0)&(f.phot_g_mean_mag>=20.5)&(f.phot_g_mean_mag<21)].reset_index(drop=True)
idx,j,sep,_=search_around_sky(sky(b),sky(f),8*u.arcsec)
def values(x):return x[['pmra_error','pmdec_error','parallax_error']].to_numpy()
err=values(f)[j]
cov=np.tile(np.eye(3),(len(j),1,1))
for a,k,col in [(0,1,'pmra_pmdec_corr'),(0,2,'parallax_pmra_corr'),(1,2,'parallax_pmdec_corr')]:
    cov[:,a,k]=cov[:,k,a]=f[col].values[j]
cov*=err[:,:,None]*err[:,None,:]
def score(diff,v):
    return np.exp(-.5*np.einsum('ij,ijk,ik->i',diff,np.linalg.inv(v),diff))
centre=[s.pmra.median(),s.pmdec.median(),np.average(s.parallax-s.tentative_parallax_bias,weights=s.parallax_error**-2)]
group=score(astrom(f)[j]-centre,cov+np.diag(np.square([.05,.05,.02])))
relative=score(astrom(f)[j]-astrom(b)[idx],cov+np.eye(3)[None,:,:]*values(b)[idx,:,None]**2)
clean=f.source_id.isin(flag).values[j]
print('primary/edges',len(b),len(j),'primaries with edges',len(set(idx)))
# Preselect nearest neighbours in magnitude, proper motion and corrected parallax.
rng=np.random.default_rng(1524)
rows=[]
for region,control in [('field',b.r.between(9,29)),('local',b.r.between(0,12)&~m)]:
    choices=np.flatnonzero(control)
    feat=np.column_stack([b.phot_g_mean_mag/.4,astrom(b)/[.4,.4,.12]])
    for size in [16,64,256]:
        distances,ids=cKDTree(feat[choices]).query(feat[m],k=size)
        pools=choices[ids]
        draws=np.full((5000,24),-1)
        for k in np.argsort(-distances[:,-1]):
            left=np.arange(len(draws))
            for repeat in range(60):
                trial=rng.choice(pools[k],len(left))
                available=~(draws[left]==trial[:,None]).any(axis=1)
                draws[left[available],k]=trial[available]
                left=left[~available]
                if not len(left):break
        assert (draws>=0).all()
        # Sum each neighbour only once, using closest selected primary.
        order=np.argsort(sep.arcsec)
        pairs={i:[] for i in np.unique(idx)}
        for k in order:pairs[idx[k]].append(k)
        def unique(sample):
            candidates=[k for i in sample for k in pairs.get(i,())]
            if not candidates:return np.zeros(4)
            ordered=sorted(candidates,key=lambda k:seps[k])
            selected={}
            for k in ordered:selected.setdefault(j[k],k)
            ix=list(selected.values())
            return [len(ix),group[ix].sum(),relative[ix].sum(),(relative[ix]*clean[ix]).sum()]
        seps=sep.arcsec
        obs=unique(np.flatnonzero(m))
        assert obs[0]==7 and abs(obs[1]-3.033134)<1e-5
        null=np.array([unique(row) for row in draws])
        for h,key in enumerate(['count','group','relative','relative_clean']):
            rows.append([region,size,key,np.median(distances),obs[h],null[:,h].mean(),(null[:,h]>=obs[h]).sum(),len(null)])
result=pd.DataFrame(rows,columns='region pool metric median_scaled_distance observed expected reached trials'.split())
result.to_csv(out/'matched_pairs.csv',index=False,float_format='%.6f')
print(result[result.metric=='relative_clean'].round(4).to_string(index=False))

leads=pd.read_csv(out/'pair_candidates.csv')
first=b.set_index('source_id').loc[leads.primary].reset_index()
second=f.set_index('source_id').loc[leads.source_id].reset_index()
dx=astrom(second)-astrom(first)
sigma=np.hypot(values(first),values(second))
orientation=sky(first).position_angle(sky(second)).deg
separation=sky(first).separation(sky(second)).arcsec
assert np.allclose(separation,leads.arcsec,atol=.0002)
summary=pd.DataFrame(dict(lead=np.arange(1,len(first)+1),primary=first.source_id,faint=second.source_id,
    separation_arcsec=separation,pa_deg=orientation,primary_corrected_pl=astrom(first)[:,2],
    pl_err=first.parallax_error,primary_pl_residual=(astrom(first)[:,2]-centre[2])/first.parallax_error,
    dpmra=dx[:,0],e_dpmra=sigma[:,0],dpmdec=dx[:,1],e_dpmdec=sigma[:,1],
    dpl=dx[:,2],e_dpl=sigma[:,2],flagged=~second.source_id.isin(flag)))
summary.to_csv(out/'pair_geometry.csv',index=False,float_format='%.6f')
print(summary[['lead','separation_arcsec','pa_deg','primary_pl_residual','dpmra','dpmdec']].round(3).to_string(index=False))
