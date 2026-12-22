"""TIC 238067278: depth at phase 0 and 0.5 after a blind quality cut. An event is dropped only if the rms of its OUT-of-dip points (10-min bins) exceeds
CUT x the median over all events at all phases; in-dip points are never looked at. The same rule is applied at every off-eclipse phase (the null)."""
import itertools,numpy as np
from concurrent.futures import ProcessPoolExecutor
P,T0,D=10.2869,2993.870,2.9; t,f=np.load('.moonshot-local/uv_tess/5504808387274770944.npy').astype(float); k=np.isfinite(t*f); t,f=t[k],f[k]
b=np.floor(t*144).astype(int); u,i=np.unique(b,return_inverse=True); n=np.bincount(i); t=np.bincount(i,t)/n; f=np.bincount(i,f)/n   # 10-min bins; 30-min data unaffected
C=[c for c in np.arange(.05,.96,.02) if abs(c-.5)>.04]
def ev(c,core,bl,od):
    N=np.round((t-T0)/P-c); x=(t-T0-(N+c)*P)*24/D; w=abs(x)<bl; o=[]
    for j in np.unique(N[w&(abs(x)<core)]):
        e=w&(N==j); b=e&(abs(x)>.6); q=e&(abs(x)<core)
        if q.sum()<2 or (b&(x<0)).sum()<3 or (b&(x>0)).sum()<3: continue
        p=np.polyfit(x[b],f[b],od); o.append((1e6*(1-np.mean(f[q]/np.polyval(p,x[q]))),1e6*np.std(f[b]/np.polyval(p,x[b])-1),t[q].mean()))
    return np.array(o).reshape(-1,3)
def run(a):
    core,bl,od=a; E={c:ev(c,core,bl,od) for c in [0,.5]+C}; m=np.median(np.concatenate([e[:,1] for e in E.values()])); L=[]
    for cut in (1.5,2,3):
        S=lambda c:E[c][E[c][:,1]<cut*m,0]; st=lambda v:f'n {len(v)} {v.mean():.0f}+-{v.std(ddof=1)/len(v)**.5:.0f} med {np.median(v):.0f}'; g=np.array([S(c).mean() for c in C if len(S(c))>4]); d=S(0).mean()
        L.append(f'core {core} bl {bl} poly {od} cut {cut} | dip {st(S(0))} | .5 {st(S(.5))} | null({len(g)}) mean {g.mean():.0f} sd {g.std():.0f} max {g.max():.0f} -> {(d-g.mean())/g.std():.1f} sd')
    if a==(.42,2.6,2): L.append('events dropped at cut 2, dip: '+str([(round(e[2]),round(e[0]),round(e[1])) for e in E[0] if e[1]>=2*m])+f' median rms {m:.0f}')
    return '\n'.join(L)
if __name__=='__main__':
    with ProcessPoolExecutor(4) as ex: print('\n'.join(ex.map(run,itertools.product((.3,.42),(1.6,2.6,4.),(1,2)))))
