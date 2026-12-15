"""Show the tension between two near-optimal solutions at a common distance."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
here=Path(__file__).resolve().parent
out=here/'results'
a=pd.read_csv(out/'iso_distance.csv')
stars=pd.read_csv(out/'stars.csv',dtype={'cc_flg':str}).merge(pd.read_csv(out/'ps_seeds.csv'),on='source_id')
s=stars[stars.clean]
ir=s[(s.ph_qual=='AAA')&(s.cc_flg=='000')]
navy='#142e42'
fig,axes=plt.subplots(1,2,figsize=(11,6.3),facecolor='#f8f8f5')
fig.subplots_adjust(left=.08,right=.97,top=.76,bottom=.22,wspace=.22)
fig.text(.07,.91,'Two age ranges fit the optical sequence',size=22,weight='bold',color=navy)
fig.text(.07,.846,'Cassiopeia   /   Distance modulus 12.7   /   Solid curves show single stars, dashed curves equal pairs',size=11,color=navy)
for ax,sample,colour,label,limits in zip(axes,[s,ir],[s.gi,ir.im-ir.j_m],['Pan-STARRS g âˆ’ i','Pan-STARRS i âˆ’ 2MASS J'],[(.5,1.95),(.7,2)]):
    ax.scatter(colour,sample.im,s=40,c=navy,zorder=4,edgecolors='white',linewidths=.8)
    ax.set(xlim=limits,ylim=(18.25 if ax==axes[0] else 16.8,14.65),xlabel=label,ylabel='Pan-STARRS i')
    ax.set_title(f'{len(sample)} stars',loc='left',color=navy,weight='bold')
    ax.grid(alpha=.18)
    for spine in ax.spines.values():spine.set_visible(False)
for model,branch,color in [('mixed','older','#007888'),('joint','young','#c25919')]:
    row=a[(a.model==model)&(a.branch==branch)&(a.dm==12.7)].iloc[0]
    code=('m' if row.feh<0 else 'p')+f'{abs(row.feh):.2f}'
    p=np.loadtxt(here/'data'/('PanSTARRS'+code+'.cmd'),usecols=[1,9,11,-1])
    n=np.loadtxt(here/'data'/('UBVRIplus'+code+'.cmd'),usecols=[14])
    mask=np.isclose(p[:,0],row.log_age)&(p[:,3]<=1)&(p[:,2]>-2)&(p[:,2]<6)
    g,i,j=np.c_[p[mask,1:3],n[mask]].T+12.7+row.reddening*np.array([3.518,1.971,.7927])[:,None]
    label=f'{10**(row.log_age-6):.0f} Myr   /   reddening {row.reddening:.2f}'
    for ax,x in zip(axes,[g-i,i-j]):
        ax.plot(x,i,color=color,lw=1.8,label=label)
        ax.plot(x,i-.7526,color=color,lw=1,ls='--')
fig.legend(*axes[0].get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.5,.075),ncol=2,frameon=False)
fig.text(.5,.04,'Illustrative MIST tracks. Age, extinction and binary fraction remain uncertain.',ha='center',color=navy,size=10)
fig.savefig(out/'isochrones.png',dpi=160)
