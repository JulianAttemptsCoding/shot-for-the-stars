"""Difference imaging: which star dims? For chosen sectors, TESScut 11x11, in-dip minus out-of-dip per event; pixel map, centroid and a 2-star PSF fit."""
import sys,io,zipfile,requests,numpy as np,warnings; warnings.filterwarnings('ignore')
from astropy.io import fits; from astropy.wcs import WCS; from concurrent.futures import ThreadPoolExecutor
ra,dec,nra,ndec=104.29619,-51.91037,float(sys.argv[1]),float(sys.argv[2]); P,T0,w=10.28680,2993.900,3.4/24
def one(s):
    try:
        r=requests.get(f'https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={ra}&dec={dec}&x=11&y=11&units=px&sector={s}',timeout=100); z=zipfile.ZipFile(io.BytesIO(r.content)); return s,[z.read(n) for n in z.namelist()]
    except Exception as e: return s,str(e)[:60]
with ThreadPoolExecutor(4) as ex: R=list(ex.map(one,[int(x) for x in sys.argv[3].split(',')]))
for s,b in R:
    if isinstance(b,str): print(s,b); continue
    for c in b[:1]:
        h=fits.open(io.BytesIO(c)); d=h[1].data; W=WCS(h[2].header); t=d['TIME']; f=d['FLUX'].astype(float); o=np.isfinite(t)&(d['QUALITY']==0)&np.isfinite(f[:,5,5]); t,f=t[o],f[o]
        f=f-np.nanpercentile(f.reshape(len(f),-1),10,axis=1)[:,None,None]; n=np.round((t-T0)/P); x=t-T0-n*P; D=[]
        for j in np.unique(n):
            a=n==j; q=a&(abs(x)<.4*w); c1=a&(x<-.7*w)&(x>-1.8*w); c2=a&(x>.7*w)&(x<1.8*w)
            if min(q.sum(),c1.sum(),c2.sum())>5: D.append((f[c1].mean(0)+f[c2].mean(0))/2-f[q].mean(0))
        if not D: print(s,'no event'); continue
        D=np.mean(D,0); M=np.nanmedian(f,0); (tx,nx),(ty,ny)=W.all_world2pix([ra,nra],[dec,ndec],0); y,X=np.mgrid[:11,:11]; best=None
        for sg in np.arange(.6,1.3,.1):
            G=[np.exp(-((X-a)**2+(y-b)**2)/2/sg**2) for a,b in ((tx,ty),(nx,ny))]; A=np.c_[G[0].ravel(),G[1].ravel(),np.ones(121)]
            cm,rm=np.linalg.lstsq(A,M.ravel(),rcond=None)[:2]
            if best is None or rm[0]<best[0]: best=(rm[0],sg,A,cm)
        _,sg,A,cm=best; cd,rd=np.linalg.lstsq(A,D.ravel(),rcond=None)[:2]; e=np.sqrt(np.diag(np.linalg.inv(A.T@A))*rd[0]/118)
        print(f'S{s}: target px ({tx:.1f},{ty:.1f}) neighbour ({nx:.1f},{ny:.1f}) | diff amplitude/err target {cd[0]/e[0]:+.1f} neighbour {cd[1]/e[1]:+.1f} | depth if on target {1e6*cd[0]/cm[0]:.0f}+-{1e6*e[0]/cm[0]:.0f} ppm, neighbour {1e6*cd[1]/cm[1]:.0f}+-{1e6*e[1]/cm[1]:.0f} | peak px {np.unravel_index(D.argmax(),D.shape)[::-1]}')
