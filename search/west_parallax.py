from west import root
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
d=pd.read_csv(root/'west_uncut.csv')
d=d[d.faint==0]
m=pd.read_csv(root/'west_mixture.csv')
m=m[(m.faint==0)&(m.radius==.16)&(m.floor==.015)]
fig,ax=plt.subplots(3,1,figsize=(9,6.5),sharex=True)
fig.subplots_adjust(top=.78,bottom=.16,hspace=.32,left=.10,right=.96)
fig.text(.10,.918,'Do the three regions share a distance?',size=19,color='#133652',weight='bold')
fig.text(.10,.86,'Bright stars selected by motion alone. The shaded strip marks the shared fit of 0.341 mas.',size=11)
for a,key,label,color in zip(ax,['35447','91779','between'],['Eastern peak   •   35447','Western peak   •   91779','Outside both peaks'],['#235a91','#008373','#b05321']):
    t=d[d.region==key].sort_values('pl')
    fit=m[m.region==key].iloc[0]
    y=np.arange(len(t))
    a.axvspan(.338,.344,color='#324e60',alpha=.18)
    a.errorbar(t.pl,y,xerr=t.sigma,fmt='.',ms=6,color=color,elinewidth=.7,alpha=.8)
    a.set_yticks([])
    a.set_title(f'{label}    /    {len(t)} stars',loc='left',fontsize=10,weight='bold',color=color)
    a.set_title(f'Component centre    {fit.mu:.3f} mas',loc='right',fontsize=10)
    a.spines[['left','top','right']].set_visible(False)
    a.grid(axis='x',alpha=.14)
ax[-1].set_xlabel('Gaia parallax after tentative bias correction (mas)')
fig.text(.10,.035,'Each row is one star, ordered by parallax. Bars show quoted uncertainties. Some stars belong to the field.',size=9)
fig.savefig(root/'west_parallax.png',dpi=155)
