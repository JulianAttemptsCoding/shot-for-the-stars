from pathlib import Path
import numpy as np,pandas as pd
p=Path('groups')
d=pd.read_csv(p/'hd35549.csv')
seed=d.source_id.isin(pd.read_csv(p/'seedsouth30_724.csv').source_id)
ra,dec=np.deg2rad(d.ra),np.deg2rad(d.dec)
a=np.c_[np.cos(ra)*np.cos(dec),np.sin(ra)*np.cos(dec),np.sin(dec)]
e=np.c_[-np.sin(ra),np.cos(ra),0*ra]
n=np.cross(a,e)
D=1000/d.parallax.to_numpy()
X=a*D[:,None]
cen=X[seed].mean(axis=0)
V=4.74047*D[:,None]/1000*(e*d.pmra.to_numpy()[:,None]+n*d.pmdec.to_numpy()[:,None])
vel=np.median(V[seed]+18*a[seed],axis=0)
# independent projections onto tangent basis
d['offset_pc']=np.hypot(e@cen,n@cen)
d['depth_pc']=D-np.linalg.norm(cen)
d['residual_kms']=np.hypot(e@vel-d.pmra*D*.00474047,n@vel-d.pmdec*D*.00474047)
d['rv_residual']=d.radial_velocity-a@vel
d['MG']=d.phot_g_mean_mag+5*np.log10(d.parallax/100)
d['seed']=seed
use=(d.ruwe<1.5)&(d.parallax_error<.13)&(abs(d.depth_pc)<15)
s=d[use&(d.offset_pc<7)&(d.residual_kms<1.25)].sort_values('offset_pc')
assert len(s)==10 and s.seed.sum()==6
sp=pd.read_csv(p/'kerr.csv')
s=s.merge(sp,on='source_id',how='left')
assert s.mem.notna().all()
s.to_csv('candidates.csv',index=False)
grid=np.mgrid[-24:25,-24:25].reshape(2,-1).T
grid=grid[(np.linalg.norm(grid,axis=1)>12)&(np.linalg.norm(grid,axis=1)<25)]
cc=cen+grid@np.stack([e[seed][0],n[seed][0]])
cc/=np.linalg.norm(cc,axis=1)[:,None]
from scipy.spatial import cKDTree
rows=[]
for width in (.8,1.25,2.):
 for radius in (5,7):
  for faint in [True,False]:
   keep=use&(d.residual_kms<width)&((d.phot_g_mean_mag>=16.5) if faint else True)
   tree=cKDTree(a[keep])
   counts=tree.query_ball_point(cc,radius/np.linalg.norm(cen),return_length=True)
   N=int((keep&(d.offset_pc<radius)).sum())
   rows.append([width,radius,faint,N,len(counts),counts.mean(),counts.max(),sum(counts>=N)])
cs=pd.DataFrame(rows,columns='speed radius faint N grids average largest at_least_N'.split())
cs.to_csv('controls.csv',index=False)
print(cs.to_string(index=False))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig,ax=plt.subplots(1,2,figsize=(10.8,5.1))
fig.subplots_adjust(left=.08,right=.975,bottom=.15,top=.77,wspace=.27)
fig.text(.055,.917,'A small group moving together in Orion?',fontsize=19,fontweight='bold',color='#132f44')
fig.text(.055,.845,'Gaia DR4   /   336 pc from Earth   /   All ten stars appeared in the broader Ori–Per candidate list.',fontsize=11,color='#40586a')
mask=use&(d.residual_kms<1.25)
for h in ax:
 h.grid(color='#e5e9eb',linewidth=.65);h.set_axisbelow(True)
 h.spines[['right','top']].set_visible(False)
ax[0].scatter(d.ra[mask],d.dec[mask],s=20,color='#c3cbd4')
ax[0].add_patch(plt.Circle((81.056,-9.424),1.19,facecolor='none',edgecolor='#687a8b',linestyle='--'))
for flag,color,label in [(True,'#185278','Original six'),(False,'#c85e25','Four fainter stars')]:
 q=s[s.seed==flag]
 ax[0].scatter(q.ra,q.dec,color=color,s=42,label=label)
 ax[1].scatter(q.bp_rp,q.MG,color=color,s=42)
ax[0].set(xlim=(85,77),ylim=(-13.42,-5.42),xlabel='Right ascension (degrees)',ylabel='Declination (degrees)')
ax[0].legend(fontsize=9,framealpha=.92)
ax[1].set(xlabel='Gaia colour (BP − RP)',ylabel='Absolute G magnitude',ylim=(12,.7))
ax[1].text(.05,.05,'No extinction correction',transform=ax[1].transAxes,color='#607482',fontsize=9)
fig.savefig('Orion.png',dpi=170)

