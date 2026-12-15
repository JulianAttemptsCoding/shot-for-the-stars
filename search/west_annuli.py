"""Test the area between peaks using a wider cone with matched sidebands."""
from west_region import fetch,root,folder
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy.spatial import cKDTree
from scipy.stats import fisher_exact

def sky(t):
    return SkyCoord(t.ra,t.dec,unit='deg')

fetch()
cen=SkyCoord(20.44,57.34,unit='deg')
seeds=pd.read_csv(root/'six_fields.csv').set_index('seed').loc[[35447,91779]]
near=sky(seeds)
rows=[]
control=[]
for i in [0,1]:
    d=pd.read_csv(folder/f'assoc{i}.csv')
    assert len(d)<180000 and d.source_id.is_unique
    d['pl']=d.parallax-d.tentative_parallax_bias
    skypos=sky(d)
    dist=skypos.separation(cen).deg
    radius=skypos.match_to_catalog_sky(near)[1].arcmin
    pm=np.hypot(d.pmra+1.15,d.pmdec+1.14)
    for cut in [.1,.16]:
        for span in [.08,.16]:
            main=(abs(d.pl-.335)<span)&(pm<cut)
            side=(abs(d.pl-.335)<span)&(pm>.22)&(pm<.36)
            for mask in [0,8,12]:
                good=radius>=mask
                outer=(dist>=.8)&good
                for low,high in [(0,.4),(.4,.8)]:
                    region=(dist>=low)&(dist<high)&good
                    n,m=int(sum(region&main)),int(sum(region&side))
                    a,b=int(sum(outer&main)),int(sum(outer&side))
                    ratio,p=fisher_exact([[n,m],[a,b]],alternative='greater')
                    rows.append([i,cut,span,mask,low,n,m,a,b,m*a/b,ratio,p])
            # Repeat the same two holes around displaced test centres.
            x,y=np.mgrid[-1.9:1.91:.05,-1.9:1.91:.05]
            grid=cen.spherical_offsets_by(x.ravel()*u.deg,y.ravel()*u.deg)
            sep=grid.separation(cen).deg
            grid=grid[(sep>=.8)&(sep<1.99)]
            sites=SkyCoord(ra=np.r_[cen.ra.deg,grid.ra.deg],dec=np.r_[cen.dec.deg,grid.dec.deg],unit='deg')
            coords=sites.cartesian.xyz.value.T
            holes=[sites.spherical_offsets_by(*cen.spherical_offsets_to(k)).cartesian.xyz.value.T for k in near]
            def count(sel,mask):
                v=skypos[sel].cartesian.xyz.value.T
                idx,ids=cKDTree(coords).sparse_distance_matrix(cKDTree(v),2*np.sin(np.deg2rad(.4)/2),output_type='coo_matrix').nonzero()
                keep=np.ones(len(ids),bool)
                for h in holes:keep&=np.linalg.norm(h[idx]-v[ids],axis=1)>2*np.sin(np.deg2rad(mask/60)/2)
                return np.bincount(idx[keep],minlength=len(coords))
            for mask in [0,8,12]:
                n,m=count(main,mask),count(side,mask)
                ratio=n/np.maximum(m,1)
                control.append([i,cut,span,mask,n[0],m[0],np.median(n[1:]),np.median(m[1:]),sum(n[1:]>=n[0]),sum(ratio[1:]>=ratio[0]),len(grid)])
            if not i and cut==.1 and span==.08:
                t=d[main&(dist<.8)].copy()
                t['nearest_arcmin']=radius[t.index]
                t.sort_values('source_id').to_csv(root/'west_extended.csv',index=False,float_format='%.7f')
a=pd.DataFrame(rows,columns='faint pm pl hole inner n side outer outer_side expected odds nominal_p'.split())
a.to_csv(root/'west_annuli.csv',index=False,float_format='%.8g')
b=pd.DataFrame(control,columns='faint pm pl hole n side median median_side count_ge ratio_ge trials'.split())
b.to_csv(root/'west_displaced.csv',index=False)
print(b[(b.pl==.08)&(b.pm==.1)].to_string(index=False))
print(a[(a.pl==.08)&(a.pm==.1)&(a.hole==8)].round(3).to_string(index=False))
