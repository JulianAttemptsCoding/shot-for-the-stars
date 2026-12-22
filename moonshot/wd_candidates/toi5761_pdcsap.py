"""TESS-SPOC PDCSAP (corrected for neighbours' light) around every dip and phase-0.5 window of TOI-5761, each flattened with a line fitted 2.4-10 h away. -> .moonshot-local/single/toi5761_pdc.npy (BJD, flux)"""
import io,requests,numpy as np
from astropy.io import fits; from concurrent.futures import ThreadPoolExecutor
P,T0=19.5422056,2459722.313637-2457000; z=f'{428703516:016d}'; q=f'{z[:4]}/{z[4:8]}/{z[8:12]}/{z[12:]}'
def g(s):
    x=requests.get(f'https://archive.stsci.edu/hlsps/tess-spoc/s{s:04d}/target/{q}/hlsp_tess-spoc_tess_phot_{z}-s{s:04d}_tess_v1_lc.fits',timeout=60)
    if x.status_code!=200: return []
    d=fits.open(io.BytesIO(x.content))[1].data; t=np.array(d['TIME'],float); f=np.array(d['PDCSAP_FLUX'],float); k=np.isfinite(t*f)&(d['QUALITY']==0)&(f>0); t,f=t[k],f[k]; o=[]
    for h in range(int((t[0]-T0)//(P/2)),int((t[-1]-T0)//(P/2))+2):
        x0=(t-T0-h*P/2)*24; w=abs(x0)<10.5; b=w&(abs(x0)>2.4); i=abs(x0)<1.3
        if i.sum()<4 or (b&(x0<0)).sum()<6 or (b&(x0>0)).sum()<6: continue
        y=f[w]/np.polyval(np.polyfit(x0[b],f[b],1),x0[w]); o.append((s,h%2,1e6*(1-y[abs(x0[w])<1.3].mean()),t[w]+2457000,y))
    return o
with ThreadPoolExecutor(6) as ex: R=[y for r in ex.map(g,(18,19,25,26,40,52,53,58,59,73,78,79,85,86)) for y in r]
for h in (0,1): v=np.array([r[2] for r in R if r[1]==h]); print('phase',h/2,'events',len(v),'median %.0f mean %.0f +- %.0f'%(np.median(v),v.mean(),v.std(ddof=1)/len(v)**.5))
np.save('.moonshot-local/single/toi5761_pdc.npy',np.c_[np.concatenate([r[3] for r in R]),np.concatenate([r[4] for r in R])])
