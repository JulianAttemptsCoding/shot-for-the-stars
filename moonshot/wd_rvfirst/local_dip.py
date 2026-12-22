"""Narrow eclipse inside starspot modulation: per event, quadratic baseline fitted to |x| in (0.6,2.6) T14 with the eclipse masked, on RAW flux.
usage: local_dip.py targets.csv sid P T0(BTJD at companion-behind) tic"""
import sys,io,requests,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore')
from astropy.io import fits; from concurrent.futures import ThreadPoolExecutor
S=int(sys.argv[2]); P,T0=float(sys.argv[3]),float(sys.argv[4]); tic=int(sys.argv[5]); r=pd.read_csv(sys.argv[1]).set_index('source_id').loc[S]; T14=P/np.pi*r.radius_flame/(215.03*((r.mass_flame+r.m2min)*(P/365.25)**2)**(1/3))
z=f'{tic:016d}'; pth=f'{z[:4]}/{z[4:8]}/{z[8:12]}/{z[12:]}'; secs=[int(x['sector']) for x in requests.get(f'https://mast.stsci.edu/tesscut/api/v0.1/sector?ra={r.ra}&dec={r.dec}',timeout=60).json()['results'] if int(x['sector'])<200]
def one(a):
    k,s=a; u=f'https://archive.stsci.edu/hlsps/tess-spoc/s{s:04d}/target/{pth}/hlsp_tess-spoc_tess_phot_{z}-s{s:04d}_tess_v1_lc.fits' if k=='SPOC' else f'https://archive.stsci.edu/hlsps/qlp/s{s:04d}/{pth}/hlsp_qlp_tess_ffi_s{s:04d}-{z}_tess_v01_llc.fits'
    try:
        q=requests.get(u,timeout=50)
        if q.status_code!=200: return
        d=fits.open(io.BytesIO(q.content))[1].data; f=np.array(d['PDCSAP_FLUX' if k=='SPOC' else 'SAP_FLUX'],float); t=np.array(d['TIME'],float); o=np.isfinite(t*f)&(d['QUALITY']==0)&(f>0); return k,s,t[o],f[o]/np.median(f[o])
    except Exception: return
with ThreadPoolExecutor(6) as ex: R=[x for x in ex.map(one,[(k,s) for k in ('SPOC','QLP') for s in secs]) if x]
print(S,'sectors',secs,'got',[(x[0],x[1],len(x[2])) for x in R],'T14(b=0) %.2f h'%(T14*24))
def ev(k,c,w=T14):
    O=[];X=[];Y=[]
    for kk,s,t,f in R:
        if kk!=k: continue
        n=np.round((t-T0)/P-c); x=t-T0-(n+c)*P
        for j in np.unique(n):
            a=n==j; b=a&(abs(x)>.6*w)&(abs(x)<2.6*w); q=a&(abs(x)<.42*w)
            if q.sum()<2 or (b&(x<0)).sum()<3 or (b&(x>0)).sum()<3: continue
            p=np.polyfit(x[b],f[b],2); g=a&(abs(x)<2.6*w); y=1e6*(1-f[g]/np.polyval(p,x[g])); O.append((s,1e6*(1-(f[q]/np.polyval(p,x[q])).mean()))); X+=list(x[g]*24); Y+=list(y)
    return O,np.array(X),np.array(Y)
for k in ('SPOC','QLP'):
    G=[]
    for c in np.arange(0,1,.05):
        O,_,_=ev(k,c); v=np.array([o[1] for o in O]); G.append((c,len(v),v.mean() if len(v)>2 else np.nan,v.std(ddof=1)/len(v)**.5 if len(v)>2 else np.nan))
    if not np.isfinite(G[0][2]): print(k,'no events'); continue
    off=np.array([g[2] for g in G if min(g[0],1-g[0])>.08 and abs(g[0]-.5)>.08]); print(k,'dip: n %d %.0f +- %.0f'%G[0][1:],'| phase .5: n %d %.0f +- %.0f'%G[10][1:],'| 16 other phases: mean %.0f std %.0f max %.0f'%(np.nanmean(off),np.nanstd(off),np.nanmax(off)))
    O,X,Y=ev(k,0); s=sorted({o[0] for o in O}); print('  by sector',[(i,round(np.mean([o[1] for o in O if o[0]==i])),sum(o[0]==i for o in O)) for i in s]); e=np.linspace(-2.6*T14*24,2.6*T14*24,22); print('  profile h:ppm',[(round((e[i]+e[i+1])/2,2),int(np.median(Y[(X>=e[i])&(X<e[i+1])]))) for i in range(21) if ((X>=e[i])&(X<e[i+1])).sum()>2])
