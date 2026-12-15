"""Photometric evidence for the first two projected pairs."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from pathlib import Path
import pandas as pd
import numpy as np
out=Path(__file__).resolve().parent/'results'
measured=pd.read_csv(out/'image_recovery.csv')
control=pd.read_csv(out/'image_controls.csv')
a=measured.merge(control,on=['lead','band']).set_index(['lead','band'])
fig,axes=plt.subplots(1,2,figsize=(11,5.4),facecolor='#f7f8f6')
ink='#163447'
fig.subplots_adjust(left=.07,right=.97,top=.71,bottom=.24,wspace=.28)
fig.text(.064,.9,'Both close neighbours appear in Pan-STARRS',fontsize=21,color=ink,weight='bold')
fig.text(.064,.82,'Offset between the fitted secondary and the Gaia prediction, relative to the primary',fontsize=12,color=ink)
for i,ax in enumerate(axes,1):
    ax.set_title(['1     Gaia separation 1.73″','2     Gaia separation 2.81″'][i-1],loc='left',fontweight='bold',fontsize=12,color=ink,pad=12)
    for y,band in enumerate('zir'):
        row=a.loc[(i,band)]
        ax.plot([row.error,row['min']],[y,y],color='#d7dddc',lw=2)
        ax.scatter(row.error,y,color='#00796c',s=58,zorder=2)
        ax.scatter(row['min'],y,marker='|',color='#ad4c19',s=225,lw=3,zorder=2)
        ax.text(row.error+.04,y+.08,f'{row.error:.3f}″',color=ink,fontsize=10)
    ax.set(xlim=(-.05,2),ylim=(-.55,2.55),yticks=[0,1,2],yticklabels=list('zir'),xlabel='Position difference (arcsec)')
    ax.set_xticks([0,.5,1,1.5,2])
    ax.grid(axis='x',alpha=.15)
    ax.set_axisbelow(True)
    for spine in ax.spines.values():spine.set_visible(False)
fig.legend([Line2D([],[],color='#00796c',marker='o',ls=''),Line2D([],[],color='#ad4c19',marker='|',ms=13,mew=3,ls='')],['Candidate residual peak','Closest control residual peak'],loc='lower center',bbox_to_anchor=(.5,.058),ncol=2,frameon=False)
fig.text(.5,.035,'Each fit starts from the brightest residual 1–3.25 arcsec from the primary. Alignment alone cannot establish orbital motion.',ha='center',color=ink,fontsize=9)
fig.savefig(out/'recovery.png',dpi=160)
