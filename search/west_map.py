"""Render the observed sky and colour distribution for the masked sample."""
from west import root
from astropy.coordinates import SkyCoord
from scipy.stats import theilslopes
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

a=pd.read_csv(root/'six_candidates.csv')
a=a[a.seed.isin([35447,91779])]
b=pd.read_csv(root/'west_between.csv')
ref=pd.read_csv(root/'six_fields.csv').set_index('seed')
fig,(ax,cmd)=plt.subplots(1,2,figsize=(11,5.8))
fig.subplots_adjust(left=.075,right=.97,bottom=.19,top=.82,wspace=.24)
fig.text(.072,.91,'Cassiopeia   /   Stars beyond the two peaks',fontsize=19,weight='bold',color='#18324b')
fig.text(.073,.857,'Gaia DR4    •    The two dashed circles mask the original centres in the wider search.',fontsize=11)
cen=SkyCoord(20.44,57.34,unit='deg')
def xy(t):
    x,y=cen.spherical_offsets_to(SkyCoord(t.ra,t.dec,unit='deg'))
    return x.arcmin,y.arcmin
ax.add_patch(plt.Circle((0,0),24,fill=False,color='#96a8b7'))
for k in [35447,91779]:
    x,y=xy(ref.loc[k])
    ax.add_patch(plt.Circle((x,y),8,fill=False,linestyle='--',color='#597184'))
    ax.text(x,y+9,str(k),color='#16344d',ha='center',fontsize=9)
for t,name,color,size,z in [(b[b.phot_g_mean_mag>=18.5],'Faint selection (50)','#da8547',21,2),(b[b.phot_g_mean_mag<18.5],'Bright selection (22)','#11817b',35,3),(a,'Original seeds (26)','#243958',30,4)]:
    args=dict(s=size,color=color,label=name,zorder=z,edgecolor='white',linewidth=.5)
    ax.scatter(*xy(t),**args)
    cmd.scatter(t.bp_rp,t.phot_g_mean_mag,**args)
ax.set(xlim=(29,-29),ylim=(-26,26),xlabel='East offset (arcmin)',ylabel='North offset (arcmin)',aspect='equal')
m,c,*_=theilslopes(a.bp_rp,a.phot_g_mean_mag,method='joint')
y=np.linspace(14.9,20.5)
cmd.plot(m*y+c,y,ls='--',color='#7d90a3',lw=1,label='Seed fit and extrapolation')
cmd.set(xlabel='Gaia BP − RP (mag)',ylabel='Gaia G (mag)',ylim=(20.8,10.9))
for p in (ax,cmd):
    p.spines[['top','right']].set_visible(False)
    p.grid(alpha=.14)
    p.set_axisbelow(True)
fig.legend(*cmd.get_legend_handles_labels(),loc='lower center',ncol=4,frameon=False,bbox_to_anchor=(.5,.025))
fig.savefig(root/'west_map.png',dpi=160)
