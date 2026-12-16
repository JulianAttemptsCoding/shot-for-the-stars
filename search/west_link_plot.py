"""Map the corridor, reference stars and sensitivity to endpoint trimming."""
from west_bridge import link,root,sky,offsets,rotate
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
e=pd.read_csv(root/'west_endpoints.csv')
d,l=link(e)
fig,(ax,b)=plt.subplots(1,2,figsize=(11,5.4),gridspec_kw={'width_ratios':[1.7,1]})
fig.subplots_adjust(top=.74,bottom=.24,wspace=.3,left=.073,right=.98)
fig.text(.07,.896,'Cassiopeia   /   Is there a connection to HSC 1001?',weight='bold',fontsize=17,color='#17334d')
fig.text(.07,.818,'The only hot star with a measured velocity in the connecting strip lies close to the known cluster.',size=11)
test=pd.read_csv(root/'west_link_sample.csv')
ax.fill_between([.25,l-.25],-.28,.28,color='#e5eff5')
ax.fill_between([.37,l-.37],-.20,.20,color='#ccdee8')
for label,mask,color in [('Strip sample',d.source_id.isin(test.source_id),'#8095a4'),('Western peak',d.candidate,'#00796e'),('HSC 1001',d.hsc,'#253856')]:
    t=d[mask]
    ax.scatter(t.along,t.across,s=18 if label=='Strip sample' else 27,color=color,edgecolors='white',lw=.45,label=label)
q=d[d.source_id==413633907855329024].iloc[0]
ax.scatter(q.along,q.across,s=112,marker='*',color='#bc511e',zorder=5)
ax.annotate('TYC 3677-760-1',xy=(q.along,q.across),xytext=(.65,.36),arrowprops=dict(arrowstyle='->',color='#bc511e'),fontsize=9,color='#9b4219')
ax.set(xlim=(-.24,l+.24),ylim=(-.51,.51),xlabel='Distance along the connecting line (degrees)',ylabel='Perpendicular offset (degrees)')
ax.set_aspect('equal')
ax.legend(frameon=False,ncol=3,bbox_to_anchor=(.49,-.26),loc='center',fontsize=8)
a=pd.read_csv(root/'west_link_tests.csv')
for i,color in enumerate(['#00796e','#253856']):
    t=a[(a.faint==i)&(a.trim==.37)&(a['sample']!='poor_fit')]
    y=np.array([2,1,0])+.095*(1-2*i)
    b.errorbar(t.adjusted_odds,y,xerr=[t.adjusted_odds-t.low,t.high-t.adjusted_odds],fmt='o',color=color,capsize=3,label=['Bright','Faint'][i])
b.axvline(1,color='#8399ab',ls='--')
b.set_xscale('log')
b.set_yticks([2,1,0],['Motion','+ distance','+ colour'])
b.set_ylim(-.45,2.45)
b.set_xticks([.5,1,2,4,8,16],['0.5','1','2','4','8','16'])
b.set_xlabel('Adjusted odds ratio')
b.legend(frameon=False,ncol=2,loc='center',bbox_to_anchor=(.5,-.29),fontsize=9)
for panel in (ax,b):
    panel.spines[['top','right']].set_visible(False)
    panel.grid(alpha=.14)
    panel.set_axisbelow(True)
fig.text(.07,.029,'Right panel uses the darker strip. Intervals crossing 1 are compatible with no excess over the comparison strips.',size=9)
fig.savefig(root/'west_corridor.png',dpi=155)
