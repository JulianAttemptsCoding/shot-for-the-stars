"""Depths at phase 0 and 0.5 for the other systems, against baseline length, core width and polynomial order; off-eclipse phases give the null scatter."""
import glob,itertools,numpy as np
from concurrent.futures import ProcessPoolExecutor
J=[('TOI-5307','2581395161599229952',5.29799,943.9564,1.53),('TOI-6493','5505926113861515392',3.066699,3007.949,1.49),('TIC 238067278','5504808387274770944',10.2869,2993.870,2.9),('TOI-5761','',19.541815,2722.31075,3.6)]
def run(a):
    name,sid,P,T0,D=a; o=[]
    if sid:
        fs=sorted(glob.glob(f'.moonshot-local/*_tess/{sid}.npy'),key=lambda f:-np.load(f).shape[1]); d=np.load(fs[0]).astype(float); src=fs[0]
    else: src='.moonshot-local/single/toi5761_lc.npy'; d=np.load(src).T.astype(float); d[0]=d[0]-2457000 if np.nanmedian(d[0])>2e6 else d[0]
    t,f=d; k=np.isfinite(t*f); t,f=t[k],f[k]
    def dep(c,core,mask,bl,od):
        n=np.round((t-T0)/P-c); x=(t-T0-(n+c)*P)*24/D; r=[]
        w=abs(x)<bl; tt,ff,nn,xx=t[w],f[w],n[w],x[w]
        for j in np.unique(nn[abs(xx)<core]):
            e=nn==j; b=e&(abs(xx)>mask); i=e&(abs(xx)<core)
            if i.sum()<3 or (b&(xx<0)).sum()<4 or (b&(xx>0)).sum()<4: continue
            q=np.polyfit(xx[b],ff[b],od); r.append(1e6*(1-np.mean(ff[i]/np.polyval(q,xx[i]))))
        r=np.array(r); return (len(r),r.mean(),np.median(r),r.std(ddof=1)/len(r)**.5) if len(r)>1 else (len(r),np.nan,np.nan,np.nan)
    o.append(f'== {name} {src} points {len(t)}')
    for core,bl,od in itertools.product((.3,.42),(1.6,2.6,4.),(1,2)):
        G=np.array([dep(c,core,.6,bl,od)[1] for c in np.arange(.06,.96,.03) if abs(c-.5)>.07]); G=G[np.isfinite(G)]; a0,a5=dep(0,core,.6,bl,od),dep(.5,core,.6,bl,od)
        o.append(f'core {core} bl {bl} poly {od} | dip n {a0[0]} {a0[1]:.0f}+-{a0[3]:.0f} | .5: n {a5[0]} mean {a5[1]:.0f}+-{a5[3]:.0f} med {a5[2]:.0f} | null mean {G.mean():.0f} sd {G.std():.0f} | upper(2sd) {a5[1]+2*max(G.std(),a5[3]):.0f}')
    return '\n'.join(o)
if __name__=='__main__':
    with ProcessPoolExecutor(4) as ex: print('\n'.join(ex.map(run,J)))
