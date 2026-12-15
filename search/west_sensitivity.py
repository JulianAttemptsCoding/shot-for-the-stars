"""Test mixture fits with other field distributions and a direct parallax count."""
from west_mixture import fit
from west_members import root,sky,sample,folder
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy.spatial import cKDTree

d=sample()
d=d[d.phot_g_mean_mag<18.5]
seeds=pd.read_csv(root/'six_fields.csv').set_index('seed').loc[[35447,91779]]
rows=[]
s=d[d.pm<.16]
for name,ctrl in [('wide',d[d.pm.between(.22,.40)]),('near',d[d.pm.between(.16,.25)]),('same',d[(d.pm<.16)&(d.r>=27)&(d.nearest>=8)])]:
    for label,mask in [('35447',sky(s).separation(sky(seeds.iloc[0])).arcmin<8),('91779',sky(s).separation(sky(seeds.iloc[1])).arcmin<8),('between',(s.r<24)&(s.nearest>=8))]:
        for toggle in [0,1]:
            t=s[mask].copy()
            field=ctrl.copy()
            if toggle:
                t['pl']=t.parallax
                field['pl']=field.parallax
            v,_,_=fit(t,field,.015)
            rows.append([name,label,toggle,*v])
out=pd.DataFrame(rows,columns='field region raw n mu lower upper fraction log_gain strong'.split())
print(out[out.raw==0][['field','region','mu','fraction','log_gain']].round(3).to_string(index=False))
out.to_csv(root/'west_sensitivity.csv',index=False,float_format='%.6f')

# Background comparison at every available centre using the wider area, with fixed motion and magnitude.
a=pd.read_csv(folder/'assoc0.csv')
a=a[np.hypot(a.pmra+1.15,a.pmdec+1.14)<.16].copy()
a['pl']=a.parallax-a.tentative_parallax_bias
cen=SkyCoord(20.44,57.34,unit='deg')
x,y=np.mgrid[-2.25:2.26:.04,-2.25:2.26:.04]
grid=cen.spherical_offsets_by(x.ravel()*u.deg,y.ravel()*u.deg)
r=grid.separation(cen).deg
grid=grid[(r>.8)&(r<2.25)]
sites=np.vstack([sky(seeds).cartesian.xyz.value.T,grid.cartesian.xyz.value.T])
tree=cKDTree(sky(a).cartesian.xyz.value.T)
idx=tree.query_ball_point(sites,2*np.sin(np.deg2rad(8/60)/2))
rows=[]
for floor in [.005,.015,.03]:
    vals=[]
    for ix in idx:
        t=a.iloc[ix]
        p=t.pl.values
        e=np.hypot(t.parallax_error.values,floor)
        # Maximum number of stars compatible within 1.5 sigma at ANY grid parallax.
        z=(abs(np.arange(.15,.551,.005)[:,None]-p)/e<1.5).sum(axis=1)
        vals.append([len(ix),max(z),sum(abs(.341-p)<1.5*e)])
    b=np.array(vals)
    for k,n in enumerate(seeds.index):
        rows.append([n,floor,*b[k],len(grid),*(b[2:]>=b[k]).sum(axis=0),*b[2:].max(axis=0)])
out=pd.DataFrame(rows,columns='seed floor n best fixed centres ge_n ge_best ge_fixed max_n max_best max_fixed'.split())
print(out[out.floor==.015].to_string(index=False))
out.to_csv(root/'west_check.csv',index=False)
