"""Plot diagnostic counts and individual scores. Dark symbols show the five leads."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
from pathlib import Path
out=Path(__file__).resolve().parent/'results'
p=pd.read_csv(out/'close_sources.csv')
r=pd.read_csv(out/'pair_tests.csv')
navy='#18354a'
teal='#007c78'
fig,(ax,bx)=plt.subplots(1,2,figsize=(11,5.9),facecolor='#faf9f5')
fig.subplots_adjust(left=.085,right=.965,top=.752,bottom=.22,wspace=.3)
fig.text(.065,.906,'Faint neighbours of 24 bright stars',size=22,color=navy,weight='bold')
fig.text(.065,.833,'Cassiopeia    /    Gaia DR4    /    20.5 ≤ G < 21    /    Each faint source counts once',size=12,color=navy)
for a in [ax,bx]:
    a.grid(axis='y',alpha=.23)
    a.set_axisbelow(True)
    for spine in a.spines.values():spine.set_visible(False)
ax.set_title('A   Agreement with group motion and parallax',loc='left',size=10.5,weight='bold',color=navy,pad=12)
for i,t in p.iterrows():
    mark='x' if t.unreliable_astrometry else 'o'
    ax.scatter(t.sep,t.weight,color=teal if t.weight>.3 and t.sep<8 else '#8b98a4',s=55,marker=mark)
ax.set(xlim=(0,12.3),ylim=(-.05,1.06),ylabel='Astrometric weight',xlabel='Nearest bright candidate (arcsec)')
ax.axvline(8,ls=':',color=navy,alpha=.6)
ax.set_xticks([0,2,4,6,8,10,12])
bx.set_title('B   Sum of weights inside each radius',loc='left',size=10.5,weight='bold',color=navy,pad=12)
a=r[(r.metric=='score')&(r.control=='shift')]
b=r[(r.metric=='score')&(r.control=='rotate')]
x=np.arange(4)
for k,(h,label,col) in enumerate([(a.observed,'Observed',teal),(a.expected,'Shifted',navy),(b.expected,'Rotated','#aab2b8')]):
    bx.bar(x+.23*(k-1),h,width=.22,label=label,color=col)
bx.set_xticks(x,a.radius)
bx.set(xlabel='Search radius (arcsec)',ylim=(0,3.85))
bx.legend(frameon=False,ncol=3,fontsize=8.5,loc='upper left',columnspacing=1)
fig.text(.065,.086,'Crosses indicate flagged astrometry. Weights measure agreement with the group and do not give binding probabilities.',fontsize=10,color=navy)
fig.savefig(out/'faint_pairs.png',dpi=160)
