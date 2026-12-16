"""Plot measured positions and compare the pair with local Gaia motion controls."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from astropy.coordinates import SkyCoord
ROOT=Path(__file__).resolve().parent
CACHE=ROOT.parent/'search/groups'
def draw(key):
    r=next(v for v in pd.read_csv(ROOT/'review.csv').itertuples() if v.id1==key)
    cat=pd.read_csv(CACHE/f'julfield{key}.csv').set_index('source_id')
    ref=cat.loc[key]
    cen=SkyCoord(ref.ra,ref.dec,unit='deg')
    sky=SkyCoord(cat.ra,cat.dec,unit='deg')
    x,y=cen.spherical_offsets_to(sky)
    cat['east']=x.arcsec
    cat['north']=y.arcsec
    cat['radius']=cen.separation(sky).arcsec
    a,b=cat.loc[key],cat.loc[int(r.id2)]
    fig,(ax,pm)=plt.subplots(1,2,figsize=(10,5))
    dark='#183349'
    blue='#007b87'
    red='#bf471b'
    bg='#acbac6'
    for panel in [ax,pm]:
        panel.set_aspect('equal')
        panel.spines[['top','right']].set_visible(False)
        panel.grid(alpha=.15)
    w=max(6.5,r.sep*1.65)
    sel=cat[cat.radius<w*1.5]
    ax.scatter(sel.east,sel.north,c=bg,s=10,zorder=2)
    ax.plot([0,b.east],[0,b.north],ls=':',c=dark)
    ax.set_xlim(w,-w)
    ax.set_ylim(-w,w)
    ax.set_xlabel('East offset (arcsec)')
    ax.set_ylabel('North offset (arcsec)')
    ax.set_title(f'Projected separation of {r.au:,.0f} AU',color=dark)
    outer=cat[(cat.radius>33)&(cat.radius<720)]
    pm.scatter(outer.pmra,outer.pmdec,c=bg,s=5,alpha=.5,lw=0)
    pm.set_xlim(a.pmra-6,a.pmra+6)
    pm.set_ylim(a.pmdec-6,a.pmdec+6)
    pm.set_xlabel('Eastward motion (mas/yr)')
    pm.set_ylabel('Northward motion (mas/yr)')
    pm.set_title(f'Motion difference of {r.dpm:.3f} mas/yr',color=dark)
    for obj,name,c,size,off in [(a,'Known binary',blue,115,(9,8)),(b,'Candidate companion',red,38,(-65,-18))]:
        ax.scatter(obj.east,obj.north,c=c,s=size,zorder=4)
        ax.annotate(name,(obj.east,obj.north),textcoords='offset points',xytext=off,color=c,weight='bold',fontsize=9)
        pm.scatter(obj.pmra,obj.pmdec,c=c,s=size,zorder=4)
    fig.suptitle('A possible third star   /   Gaia DR4 '+str(key),weight='bold',color=dark,fontsize=15)
    fig.text(.5,.02,'Gaia catalog positions, north up and east left. Gray points in the motion plot are surrounding stars within 12 arcminutes.',ha='center',fontsize=9)
    fig.tight_layout(rect=(0,.06,1,.97))
    fig.savefig(ROOT/f'{key}.png',dpi=165)
    plt.close(fig)

if __name__=='__main__':
    import sys
    for arg in sys.argv[1:]:
        draw(int(arg))
