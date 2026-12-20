"""Replot the cached TESS observations without network access."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
from measure import ROOT,T,P,R

fig,axes=plt.subplots(1,2,figsize=(10,4.3),sharey=True)
sectors=pd.read_csv(ROOT/'summary.csv').sector
for i,n in enumerate(sectors):
    d=pd.read_csv(ROOT/f'sector{n}.csv.gz')
    for ax,period in zip(axes,[P,R/6]):
        phase=((d.btjd-T)/period+.25)%1-.25
        groups=d.relative.groupby(np.floor((phase+.25)*180))
        y=groups.median()
        ax.scatter((y.index+.5)/180-.25,100*y,s=6,color=plt.cm.viridis(.05+i*.16),
                   label=str(n),linewidths=0)
for ax,title in zip(axes,['Gaia eclipse period   1.606891 d','One sixth of the velocity period   1.579554 d']):
    ax.set_title(title,fontsize=11,pad=10)
    ax.set_xlabel('Orbital phase')
    ax.set_xticks([-.25,0,.25,.50,.75])
    ax.grid(alpha=.15)
    ax.set_axisbelow(True)
    ax.spines[['top','right']].set_visible(False)
axes[0].set_ylabel('Flux change (%)')
axes[1].legend(title='TESS sector',ncol=3,loc='lower center',fontsize=8,markerscale=2)
fig.suptitle('TIC 463549712   •   Six sectors align at the eclipse period',weight='bold',fontsize=14)
fig.text(.5,.025,'Each dot is a phase-bin median within one sector. Both panels use the same reference epoch.',ha='center',fontsize=9)
fig.tight_layout(rect=(0,.055,1,.96))
fig.savefig(ROOT/'clocks.png',dpi=140)
