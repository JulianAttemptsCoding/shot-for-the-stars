"""Conditional sky permutation at two fixed astrometric selections."""
from west import folder,root
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from astropy.coordinates import SkyCoord
import astropy.units as u

def sky(d):
    return SkyCoord(d.ra,d.dec,unit='deg')
def vec(s):
    return s.cartesian.xyz.value.T
q=pd.read_csv(folder/'cone_west.csv')
g=pd.read_csv(root/'west_photometry.csv')
c=pd.read_csv(root/'six_fields.csv').set_index('seed')
cen=SkyCoord(20.44,57.34,unit='deg')
x,y=np.mgrid[-42:43,-42:43]
grid=cen.spherical_offsets_by(x.ravel()*u.arcmin,y.ravel()*u.arcmin)
grid=grid[grid.separation(cen).arcmin<=42]
ref=c.loc[g.seed]
tree=cKDTree(np.vstack([vec(sky(ref)),vec(grid)]))
radius=2*np.sin(np.deg2rad(.1)/2)
rows=[]
rng=np.random.default_rng(1356)
for low,hi in [(0,18.5),(18.5,20.5)]:
    d=q[(q.phot_g_mean_mag>=low)&(q.phot_g_mean_mag<hi)].reset_index(drop=True)
    strata=[np.floor(d.phot_g_mean_mag),np.floor(d.bp_rp.fillna(-99)*4)]
    bins=d.groupby(strata).indices
    v=vec(sky(d))
    from scipy.sparse import csr_matrix
    pairs=cKDTree(v).sparse_distance_matrix(tree,radius,output_type='coo_matrix')
    maps=csr_matrix((np.ones(len(pairs.row),dtype=np.int32),(pairs.row,pairs.col)),shape=pairs.shape)
    sites=np.vstack([vec(sky(ref)),vec(grid)])
    for i,a in enumerate(g.itertuples()):
        z=np.maximum(np.hypot((d.pmra-a.pmra)/np.hypot(.05,d.pmra_error),(d.pmdec-a.pmdec)/np.hypot(.05,d.pmdec_error)),abs(d.parallax-d.tentative_parallax_bias-a.DR4_corrected_pl)/np.hypot(.02,d.parallax_error))
        keep=(z<2.5).values
        def peak(ids):
            n=np.bincount(maps[ids].indices,minlength=tree.n)
            # Greedy second peak at least 30 arcmin from the first.
            j=n.argmax()
            remote=(sites@sites[j])<np.cos(np.deg2rad(.5))
            return n[i],n[j],n[remote].max(),j,np.argmax(n*remote)
        obs,top,second,first_id,next_id=peak(keep)
        coords=SkyCoord(x=sites[[first_id,next_id],0],y=sites[[first_id,next_id],1],z=sites[[first_id,next_id],2],representation_type='cartesian').spherical
        pos=[*coords.lon.deg,*coords.lat.deg]
        for quality in [0,1]:
            key=strata+[np.floor(np.log2(d.parallax_error)*3)] if quality else strata
            bins=d.groupby(key).indices
            pools=[(b,sum(keep[b])) for b in bins.values() if keep[b].any()]
            sims=np.array([peak(np.concatenate([rng.choice(b,n,replace=False) for b,n in pools])) for _ in range(2000)])
            rows.append([quality,*pos,a.seed,low,hi,sum(keep),obs,top,sims[:,0].mean(),sum(sims[:,0]>=obs),sum(sims[:,1]>=obs),len(sims),second,sum((sims[:,1]>=top)&(sims[:,2]>=second))])
out=pd.DataFrame(rows,columns='quality ra1 ra2 dec1 dec2 seed low high eligible observed field_max expected local_ge max_ge draws second joint_ge'.split())
print(out.to_string(index=False))
out.to_csv(root/'west_shuffle.csv',index=False,float_format='%.6f')
