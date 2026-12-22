"""Download only the planned sectors; keep RAW flux (SPOC PDCSAP if present, else QLP SAP) in 10-min bins. Saves cache/<gaia>.npz: t,f,sec,src. Resumable.
usage: fetch.py plan.csv ticmap.csv cache [max_sectors_per_star]"""
import sys,io,os,requests,numpy as np,pandas as pd,warnings,time; warnings.filterwarnings('ignore')
from astropy.io import fits; from concurrent.futures import ThreadPoolExecutor
p=pd.read_csv(sys.argv[1]); M=pd.read_csv(sys.argv[2]).drop_duplicates('gaia').set_index('gaia').tic; C=sys.argv[3]; mx=int(sys.argv[4]) if len(sys.argv)>4 else 8; os.makedirs(C,exist_ok=True); S=requests.Session(); S.mount('https://',requests.adapters.HTTPAdapter(pool_maxsize=16)); t0=time.time()
def get(tic,s):
    z=f'{tic:016d}'; q=f'{z[:4]}/{z[4:8]}/{z[8:12]}/{z[12:]}'
    for src,u,c in ((0,f'https://archive.stsci.edu/hlsps/tess-spoc/s{s:04d}/target/{q}/hlsp_tess-spoc_tess_phot_{z}-s{s:04d}_tess_v1_lc.fits','PDCSAP_FLUX'),(1,f'https://archive.stsci.edu/hlsps/qlp/s{s:04d}/{q}/hlsp_qlp_tess_ffi_s{s:04d}-{z}_tess_v01_llc.fits','SAP_FLUX')):
        for k in range(2):
            try:
                r=S.get(u,timeout=60)
                if r.status_code==404: break
                if r.status_code!=200: continue
                with fits.open(io.BytesIO(r.content)) as h: d=h[1].data; t=np.array(d['TIME'],float); f=np.array(d[c],float); o=np.isfinite(t*f)&(d['QUALITY']==0)&(f>0)
                if o.sum()<200: break
                t,f=t[o],f[o]/np.median(f[o]); b=np.floor(t*144).astype(int); _,i=np.unique(b,return_inverse=True); n=np.bincount(i); return np.bincount(i,t)/n,np.bincount(i,f)/n,np.full(len(n),s),np.full(len(n),src)
            except Exception: pass
def one(g):
    fn=f'{C}/{g}.npz'
    if os.path.exists(fn) or g not in M.index: return
    L=[x for x in (get(int(M[g]),int(s)) for s in p.sector[p.source_id==g].sort_values(ascending=False)[:mx]) if x]
    a=[np.concatenate([x[k] for x in L]) for k in range(4)] if L else [np.zeros(0)]*4; np.savez(fn,t=a[0],f=a[1],sec=a[2],src=a[3])
G=list(p.source_id.unique())
with ThreadPoolExecutor(12) as ex:
    for k,_ in enumerate(ex.map(one,G)):
        if k%200==0: print(k,len(G),round(time.time()-t0),flush=True)
print('done')
