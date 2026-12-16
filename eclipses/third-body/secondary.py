"""Season-stacked primary and secondary offsets against one linear ephemeris."""
import numpy as np, pandas as pd
from scipy.optimize import least_squares
from timing import qlp, cut, run, cadence, HW
SEAS={'A':[11,12],'B':[37,38],'C':[64,65]}
rows=[]
for src,get in (('qlp',qlp),('cut',cut)):
    d,tpl=run(src)
    n=d.cycle.values; t=d.t.values; w=1/d.err.values
    A=np.vstack([np.ones_like(n),n]).T; T0,P=np.linalg.lstsq(A*w[:,None],t*w,rcond=None)[0]
    for s,secs in SEAS.items():
        tt=np.concatenate([get(k)[0] for k in secs]); yy=np.concatenate([get(k)[1] for k in secs])
        cad=np.median(np.diff(get(secs[0])[0]))
        for kind,ph0 in (('primary',0.),('secondary',.5)):
            # phase in days relative to nearest predicted event
            x=((tt-T0)/P-ph0+.5)%1-.5; x*=P
            m=abs(x)<HW; cyc=np.round((tt-T0)/P-ph0)[m]; xm=x[m]; ym=yy[m]
            # remove a per-event linear baseline from out-of-eclipse wings
            yn=np.empty_like(ym)
            keep=np.zeros(len(ym),bool)
            for c in np.unique(cyc):
                k=cyc==c; e=k&(abs(xm)>0.11)
                if (e&(xm<0)).sum()<3 or (e&(xm>0)).sum()<3: continue
                yn[k]=ym[k]/np.polyval(np.polyfit(xm[e],ym[e],1),xm[k]); keep|=k
            xm,yn=xm[keep],yn[keep]
            sub=np.linspace(-.5,.5,9)*cad
            f=lambda p,x:1-p[1]*(1-tpl(np.abs(x[:,None]+sub-p[0])).mean(1))
            r=least_squares(lambda p:f(p,xm)-yn,[0,1 if kind=='primary' else .08],x_scale=[.002,.05])
            # bootstrap over individual events for an honest error
            ev=np.unique(np.round(xm*0)+0)  # placeholder
            rng=np.random.default_rng(1); bs=[]
            cycles=np.unique(cyc[keep]); ck=cyc[keep]
            for b in range(200):
                pick=rng.choice(cycles,len(cycles))
                idx=np.concatenate([np.flatnonzero(ck==c) for c in pick])
                bs.append(least_squares(lambda p:f(p,xm[idx])-yn[idx],r.x,x_scale=[.002,.05]).x[0])
            rows.append(dict(source=src,season=s,kind=kind,offset_min=r.x[0]*1440,err_min=np.std(bs)*1440,
                             depth=r.x[1]*(1-tpl(0.)),events=len(cycles)))
out=pd.DataFrame(rows); out.to_csv('season_offsets.csv',index=False,float_format='%.4f')
print(out.to_string())
