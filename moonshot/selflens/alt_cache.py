"""Per-pipeline caches (SPOC and QLP separately) of every sector that holds a front dip, for the clean systems. -> .moonshot-local/alt/<PIPE>/<id>.npz"""
import re,io,requests,numpy as np,pandas as pd
from astropy.io import fits; from concurrent.futures import ThreadPoolExecutor
d=pd.read_csv('moonshot/selflens/mass_radius.csv'); d=d[d.clean]; T=pd.read_csv('moonshot/selflens/targets_front.csv').set_index('source_id'); tic=pd.read_csv('moonshot/selflens/front_known.csv').set_index('source_id').tic
def one(a):
    g,s,pipe=a; z=f'{int(tic[g]):016d}'; q=f'{z[:4]}/{z[4:8]}/{z[8:12]}/{z[12:]}'
    u,c=(f'https://archive.stsci.edu/hlsps/tess-spoc/s{s:04d}/target/{q}/hlsp_tess-spoc_tess_phot_{z}-s{s:04d}_tess_v1_lc.fits','PDCSAP_FLUX') if pipe=='SPOC' else (f'https://archive.stsci.edu/hlsps/qlp/s{s:04d}/{q}/hlsp_qlp_tess_ffi_s{s:04d}-{z}_tess_v01_llc.fits','SAP_FLUX')
    for k in range(3):
        try:
            x=requests.get(u,timeout=60)
            if x.status_code==404: return a,None
            h=fits.open(io.BytesIO(x.content))[1].data; t=np.array(h['TIME'],float); f=np.array(h[c],float); o=np.isfinite(t*f)&(h['QUALITY']==0)&(f>0); t,f=t[o],f[o]/np.median(f[o]); _,i=np.unique(np.floor(t*144).astype(int),return_inverse=True); n=np.bincount(i); return a,(np.bincount(i,t)/n,np.bincount(i,f)/n)
        except Exception: pass
    return a,None
J=[]
for g in d.source_id:
    s=open(f'.moonshot-local/as/{g}.txt',encoding='utf-8',errors='ignore').read(); tol=max(3.5*T.sT[g],.7); S={int(a) for a,pf in re.findall(r'S(\d+) t [\d.]+ depth \d+ ppm z \d+ .*?from front ([-+][\d.]+) d',s) if abs(float(pf))<tol}; J+=[(g,x,p) for x in S for p in ('SPOC','QLP')]
R={}
with ThreadPoolExecutor(6) as ex:
    for (g,s,p),v in ex.map(one,J):
        if v is not None: R.setdefault((g,p),[]).append((s,*v))
for (g,p),v in R.items(): np.savez(f'.moonshot-local/alt/{p}/{g}.npz',t=np.concatenate([x[1] for x in v]),f=np.concatenate([x[2] for x in v]),sec=np.concatenate([np.full(len(x[1]),x[0]) for x in v]),src=np.zeros(1))
print({f'{g}':{p:sorted(x[0] for x in R.get((g,p),[])) for p in ('SPOC','QLP')} for g in d.source_id})
