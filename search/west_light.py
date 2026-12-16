"""Extra checks at the period recovered in red light."""
from west_confirm import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

d=phot(next(pd.read_csv(root/'west_shortlist.csv').query('source_id==@key').itertuples()))
period=pd.read_csv(root/'west_alias.csv').query("test=='red'").period.iloc[0]
f=1/period
p=pd.read_csv(folder/'clock_ps.csv')
p=p[(SkyCoord(p.ra,p.dec,unit='deg').separation(SkyCoord(ra,dec,unit='deg')).arcsec<.5)&(p.psfQf>.9)&(p.psfFlux>0)&(p.psfFluxErr>0)].copy()
p['hjd']=p.obsTime+2400000.5
p['mag']=-2.5*np.log10(p.psfFlux)
p['magerr']=1.086*p.psfFluxErr/p.psfFlux
p['oid']=p.filterID
print('PS1',len(p),fit(p,f))
fig,axes=plt.subplots(1,3,figsize=(11,4.2),sharey=True)
fig.subplots_adjust(top=.72,bottom=.22,wspace=.09,left=.09,right=.98)
fig.text(.085,.9,'A 3.392-day signal in three ZTF filters',fontsize=18,weight='bold',color='#16394b')
fig.text(.086,.795,'Gaia DR4 413410359093019520    /    The Gaia archive already lists a matching frequency.',fontsize=11)
rows=[]
for ax,(band,x),color in zip(axes,d.groupby('filtercode'),['#147962','#714b9a','#be522c']):
    time=x.hjd.values-2459000
    phase=(time*f)%1
    e=np.hypot(x.magerr.values,.01)
    v=pd.get_dummies(x.oid,dtype=float).values
    def chi(modes):
        u=np.column_stack([v]+[fn(2*np.pi*time*f*m) for m in modes for fn in [np.sin,np.cos]])
        coef=np.linalg.lstsq(u/e[:,None],x.mag.values/e,rcond=None)[0]
        return np.sum(((x.mag.values-u@coef)/e)**2)
    base=chi([1])
    rows.append([band,chi([])-base,base-chi([1,.5]),base-chi([1,2])])
    _,amp,shift=fit(x,f)
    xx=np.linspace(0,1,200)
    ax.plot(xx,amp*np.sin(2*np.pi*(xx+shift)),color=color,linewidth=2)
    for lo in np.arange(0,1,.1):
        k=(phase>=lo)&(phase<lo+.1)
        if k.sum()<2:continue
        y=x.delta.values[k]
        ax.errorbar(lo+.05,y.mean(),y.std(ddof=1)/np.sqrt(len(y)),fmt='o',color='#1e3949',ms=4,capsize=2)
    ax.axhline(0,color='#c2cacf',lw=.7)
    ax.set(xlim=(0,1),ylim=(.065,-.065),xticks=[0,.25,.5,.75,1])
    ax.set_title(f'{band[1]} band   /   {len(x)} observations',fontsize=10,color=color)
    ax.spines[['right','top']].set_visible(False)
axes[0].set_ylabel('Relative magnitude')
axes[1].set_xlabel('Phase at the ZTF red-band period')
fig.text(.09,.035,'Points show bin means with standard errors. Curves use individual measurements and a separate baseline per ZTF object.',fontsize=9)
fig.savefig(root/'west_light.png',dpi=155)
a=pd.DataFrame(rows,columns='band fundamental_gain subharmonic_gain harmonic_gain'.split())
a.to_csv(root/'west_harmonics.csv',index=False,float_format='%.5f')
print(a.round(2).to_string(index=False))
