"""Robustness checks for the Auriga search. Importing verify reproduces primary results."""
from verify import *
from itertools import combinations
from scipy.optimize import minimize_scalar

# Sensitivity of location and motion to removal of single stars
for key in ['parallax','pmra','pmdec']:
    val=seed[key].to_numpy()
    err=seed[key+'_error'].to_numpy()
    def objective(x):
        v=err**2+x**2
        mid=np.average(val,weights=1/v)
        return np.sum((val-mid)**2/v+np.log(v))
    std=minimize_scalar(objective,bounds=(0,.5),method='bounded').x
    leave=[np.delete(val,i).mean() for i in range(len(val))]
    print(key,'extra scatter',std,'LOO unweighted mean',min(leave),max(leave))
# Control for changes in overall density within the field
x=(g.ra-ra)*np.cos(np.radians(dec))*60
y=(g.dec-dec)*60
gx,gy=np.mgrid[-42:43,-42:43]
off=np.hypot(gx,gy)
coord=np.c_[gx[(off>=18)&(off<=42)],gy[(off>=18)&(off<=42)]]
rows=[]
for name,mask in [('bright',g.phot_g_mean_mag<18.5),('faint',g.phot_g_mean_mag.between(18.5,19.5)),('faintest',g.phot_g_mean_mag.between(19.5,20.5))]:
    for k in [1.8,2.5,3.2]:
        good=(g.ruwe<1.45)&mask
        ok=good&(g.dpl<k)&(g.z<k)
        near=g.r<9
        def around(idx):
            return cKDTree(np.c_[x[idx],y[idx]]).query_ball_point(coord,9,return_length=True)
        local=around(ok)
        density=around(good)
        rows.append([name,k,(ok&near).sum(),(good&near).sum(),len(coord),np.median(local),np.max(local),np.median(density),np.max(local/density)])
res=pd.DataFrame(rows,columns='group cut N total controls median max median_total max_fraction'.split())
res.to_csv(out/'grid.csv',index=False)
print(res.round(4).to_string(index=False))
sim=read('sim')
for a in sim[sim.otype=='Cl?'].itertuples():
    h=g[g.selected&(g.phot_g_mean_mag<18.5)]
    print(a.main_id,sum(separation(h,a.ra,a.dec)<.1))
# Does a narrow colour trend appear in the sky controls too?
from scipy.stats import theilslopes
s=seed[seed.phot_g_mean_mag>15.7]
m,b,*_=theilslopes(s.bp_rp,s.phot_g_mean_mag,method='joint')
print('robust trend',m,b)
for lo,hi in [(15.7,18.5),(18.5,19.5),(19.5,20.5)]:
    h=g[g.selected&g.phot_g_mean_mag.between(lo,hi)]
    match=abs(h.bp_rp-m*h.phot_g_mean_mag-b)<.16
    print('colour counts',lo,sum(match&(h.r<9)),sum(match&h.r.between(15,50))*81/2275)

    selected=h.index[match]
    ns=cKDTree(np.c_[x.loc[selected],y.loc[selected]]).query_ball_point(coord,9,return_length=True)
    print('grid equal/exceed',sum(ns>=sum(match&(h.r<9))),len(ns),np.median(ns),np.max(ns))
