from verify import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig,ax=plt.subplots(2,2,figsize=(12,8.6),facecolor='#f8f8f5')
fig.subplots_adjust(left=.082,right=.964,top=.784,bottom=.11,hspace=.48,wspace=.29)
navy='#142e42';blue='#006c80';red='#bc5322';grey='#a2afb8'
fig.text(.064,.93,'A compact group in Cassiopeia',size=24,weight='bold',color=navy)
fig.text(.064,.884,'18 stars share similar motions and parallaxes. Fainter stars give little additional support.',size=13,color=navy)
for a,t in zip(ax.flat,['A    Sky position','B    Proper motion','C    Colour and magnitude','D    Counts within six arcminutes']):
    a.set_title(t,loc='left',size=13,color=navy,pad=9,weight='bold')
    a.set_facecolor('#f8f8f5')
    a.spines[['top','right']].set_visible(False)
    a.spines[['left','bottom']].set_color(grey)
    a.grid(color='#e0e5e6',linewidth=.65);a.set_axisbelow(True)
    a.tick_params(labelsize=9,colors=navy)
a,b,c,d=ax.flat
for t,col,size in [(g[(g.z<2.5)&(g.phot_g_mean_mag<18.5)],grey,20),(s,blue,35)]:
    a.scatter(60*(ra-t.ra)*np.cos(np.radians(dec)),60*(t.dec-dec),s=size,c=col,edgecolors='white',linewidths=.4)
a.add_patch(plt.Circle((0,0),6,fill=False,color=navy,linestyle='--',lw=1))
a.set(xlim=(-25,25),ylim=(-13,13),xlabel='Westward offset (arcmin)',ylabel='Northward offset (arcmin)')
a.set_aspect('equal',adjustable='box')
h=g[(g.r<6)&(g.phot_g_mean_mag<18.5)]
for t,col,size in [(h,grey,8),(s,blue,32)]:
    b.scatter(t.pmra,t.pmdec,c=col,s=size,edgecolors='white',linewidths=.3)
b.set(xlabel='Eastward motion (mas/yr)',ylabel='Northward motion (mas/yr)',xlim=(pm-1.3,pm+1.3),ylim=(pn-.8,pn+.8))
for t,col,size in [(g[(g.z<2.5)&(g.r<6)],grey,16),(s,blue,35)]:
    c.scatter(t.bp_rp,t.phot_g_mean_mag,c=col,s=size,edgecolors='white',linewidths=.3)
c.set(xlabel='Gaia BP − RP (mag)',ylabel='Apparent G (mag)',ylim=(20.7,14.9),xlim=(.74,2.9))
m=main[main.release=='DR4']
x=np.arange(3)
for vals,off,col,label in [(m.observed,-.18,blue,'Observed'),(m.expected,.18,red,'Field expectation')]:
    d.bar(x+off,vals,width=.36,color=col,label=label)
    for i,val in enumerate(vals):
        d.text(i+off,val+.8,f'{val:.1f}' if off>0 else str(val),ha='center',size=10,weight='bold',color=col)
d.set_xticks(x,['G < 18.5','18.5 ≤ G < 19.5','19.5 ≤ G < 20.5'])
d.set(ylim=(0,43),ylabel='Number of stars')
d.legend(frameon=False,ncol=2,loc='upper left',fontsize=9)
fig.text(.06,.027,'A–C   Blue marks the original 18 stars. Grey shows comparison stars.    •    D   Only the first bin was used for discovery.    •    ESA / Gaia / DPAC',size=9,color=navy)
fig.savefig(out/'cassiopeia.png',dpi=160)
