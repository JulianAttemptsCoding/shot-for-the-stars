"""Diagnostic chart based on the saved Gaia cones."""
from verify import *
fig=plt.figure(figsize=(12,8),facecolor='#f9f8f5')
fig.subplots_adjust(left=.08,right=.965,top=.787,bottom=.115,hspace=.5,wspace=.31)
ink='#12293f';teal='#007871';amber='#c95326';mist='#9caebb'
fig.text(.062,.935,'A possible star cluster in Auriga',color=ink,weight=700,size=24)
fig.text(.062,.89,'16 stars share a narrow range of distances and motions. Their origin and discovery history remain open.',size=12,color='#435a6b')
ax=fig.subplots(2,2).ravel()
for h,t in zip(ax,['A    Position on the sky','B    Motion across the sky','C    Optical colour and brightness','D    Matches within 9 arcminutes']):
    h.set_title(t,loc='left',fontsize=13,weight=600,color=ink,pad=10)
    h.set_facecolor('#f9f8f5')
    h.spines[['top','right']].set_visible(False)
    h.spines[['left','bottom']].set_color('#a1afb6')
    h.grid(color='#e2e6e6',linewidth=.6)
    h.set_axisbelow(True)
    h.tick_params(labelsize=9,colors='#455765')
    h.xaxis.label.set_color(ink)
    h.yaxis.label.set_color(ink)
f=g[g.selected & (g.phot_g_mean_mag<18.5)]
a=ax[0]
a.scatter((ra-f.ra)*60*np.cos(np.radians(dec)),(f.dec-dec)*60,s=19,c=mist)
a.scatter((ra-s.ra)*60*np.cos(np.radians(dec)),(s.dec-dec)*60,s=31,c=teal,edgecolor='white',linewidth=.5)
a.add_patch(plt.Circle((0,0),9,color=ink,linestyle='--',linewidth=1,fill=False))
a.set(xlim=(-35,35),ylim=(-16,16),xlabel='Westward offset (arcmin)',ylabel='Northward offset (arcmin)')
a.set_aspect('equal',adjustable='datalim')
a=ax[1]
h=g[(g.r<9)&(g.phot_g_mean_mag<18.5)&(g.ruwe<1.45)]
a.scatter(h.pmra,h.pmdec,s=10,c=mist,alpha=.6)
a.scatter(s.pmra,s.pmdec,s=28,c=teal,edgecolor='white',linewidth=.45)
a.set(xlim=(pm-1.8,pm+1.8),ylim=(pn-1,pn+1),xlabel='Eastward motion (mas/yr)',ylabel='Northward motion (mas/yr)')
a=ax[2]
h=g[(g.r<9)&g.selected]
a.scatter(h.bp_rp,h.phot_g_mean_mag,s=16,c=mist)
a.scatter(s.bp_rp,s.phot_g_mean_mag,s=31,c=teal,edgecolor='white',linewidth=.45)
a.set(xlabel='Gaia BP − RP (mag)',ylabel='Apparent G (mag)',xlim=(.55,2.8),ylim=(20.65,13.25))
a=ax[3]
h=controls.query("release=='DR4' and radius_arcmin==9")
x=np.arange(3)
a.bar(x-.17,h['count'],width=.34,color=teal,label='Observed')
a.bar(x+.17,h.expected,width=.34,color=amber,label='Expected from surrounding field')
for j,(u,v) in enumerate(zip(h['count'],h.expected)):
    a.text(j-.17,u+1,str(u),ha='center',fontsize=10,color=teal,weight='bold')
    a.text(j+.17,v+1,f'{v:.1f}',ha='center',fontsize=10,color=amber)
a.set_xticks(x,['G < 18.5','18.5 ≤ G < 19.5','19.5 ≤ G < 20.5'])
a.set(ylabel='Number of stars',ylim=(0,51))
a.legend(loc='upper left',frameon=False,fontsize=9)
fig.text(.062,.028,'A–C   Teal marks the original 16 stars. Grey comparison stars differ by panel.    •    D   The first bin includes the search sample.    •    ESA / Gaia / DPAC',fontsize=9,color='#42586b')
fig.savefig(out/'auriga.png',dpi=170)

