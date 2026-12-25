"""All-sky map: bricks with >=2 passes in g and r in DR9 (north+south), added by DR10, added by DR11; nearby hosts on top. Prints areas."""
import numpy as np,pandas as pd,sys
from astropy.io import fits
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
S=sys.argv[1]; B=np.load(f'{S}/bricks/bricks.npz',allow_pickle=True)
def ok(n): return (B[n+'_nexp_g']>=2)&(B[n+'_nexp_r']>=2)
s=set(B['dr9n_name'][ok('dr9n')])
with fits.open(f'{S}/bricks/dr9s.fits.gz') as h: t=h[1].data; s|=set(np.asarray(t['brickname'])[(t['nexp_g']>=2)&(t['nexp_r']>=2)]); np.savez(f'{S}/bricks/dr9_names.npz',n=np.array(sorted(s)))
n10=B['dr10s_name'][ok('dr10s')]; n11=B['dr11s_name'][ok('dr11s')]; ra,dec=B['dr11s_ra'][ok('dr11s')],B['dr11s_dec'][ok('dr11s')]
in9=np.isin(n11,np.array(sorted(s))); in10=np.isin(n11,n10); c=np.where(in9,0,np.where(in10,1,2))
from astropy.coordinates import SkyCoord; g=SkyCoord(ra,dec,unit='deg').galactic.b.deg
for k,l in enumerate(('already in DR9','added by DR10','added by DR11')): print(l,round((c==k).sum()*.0623),'deg2; with |b|>20:',round(((c==k)&(abs(g)>20)).sum()*.0623))
np.savez(f'{S}/bricks/new11.npz',ra=ra,dec=dec,c=c,b=g,name=n11)
h=pd.read_csv(f'{S}/cat/hosts_all.csv')
f,a=plt.subplots(figsize=(17,9)); x=np.where(ra>300,ra-360,ra)
for k,col in enumerate(('#d9d9d9','#7fb3e6','#e6862e')): a.scatter(x[c==k],dec[c==k],s=.35,c=col,lw=0,rasterized=True)
hx=np.where(h.ra>300,h.ra-360,h.ra); m=h.D<13
a.scatter(hx[m],h.dec[m],s=(h.logLK[m]-8.5)*28,facecolors='none',edgecolors='k',lw=.9)
for X,r in zip(hx[m],h[m].itertuples()):
    if r.dec<35 and r.logLK>9.4: a.text(X,r.dec+.8,f'{r.name} {r.D:.0f}',fontsize=6,ha='center')
a.set_xlim(300,-60); a.set_ylim(-90,40); a.set_xlabel('RA (deg)'); a.set_ylabel('Dec (deg)'); a.set_title('g and r with at least 2 passes: grey in DR9, blue added by DR10, orange added by DR11. Circles: galaxies nearer than 13 Mpc'); f.tight_layout(); f.savefig(f'{S}/skymap.png',dpi=105)
