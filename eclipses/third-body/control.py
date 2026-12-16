"""Run the identical template timing on two control eclipsing binaries in the same TESS sectors."""
import numpy as np, pandas as pd, timing
from scipy.signal import find_peaks
CTL={'ctl1':dict(RA=172.1705519,DEC=-70.3355437,SECTORS=[10,11,37,38,64,65],P=1.7043133,gaia=5234338972201852160),
     'ctl2':dict(RA=168.7324098,DEC=-73.4581227,SECTORS=[11,12,37,38,64,65],P=2.6531701,gaia=5226132290431952128)}
SEASON={10:'A',11:'A',12:'A',37:'B',38:'B',64:'C',65:'C'}
out=[]
for key,c in CTL.items():
    timing.RA,timing.DEC,timing.SECTORS=c['RA'],c['DEC'],c['SECTORS']
    timing.C=f'../../search/groups/alias_{key}_'
    # provisional ephemeris: deepest minima in sector 64 and 65, refined by a linear fit of all
    t,y=np.concatenate([timing.cut(s)[0] for s in (64,65)]),np.concatenate([timing.cut(s)[1] for s in (64,65)])
    depth=1-np.percentile(y,0.5)
    pk,_=find_peaks(-y,height=-(1-0.6*depth),distance=int(0.5*c['P']/np.median(np.diff(t))))
    tm=t[pk]; n=np.round((tm-tm[0])/c['P']); P=np.polyfit(n,tm,1)[0]
    # keep only one parity (deeper minima)
    ph=((tm-tm[0])/P)%1; prim=(ph<.25)|(ph>.75)
    if y[pk][~prim].size and np.median(y[pk][~prim])<np.median(y[pk][prim]): tm=tm[~prim]
    else: tm=tm[prim]
    n=np.round((tm-tm[0])/P); P,T0=np.polyfit(n,tm,1)
    # refine P over all sectors: minimise mean flux near predicted minima (cycle counts across gaps)
    ta=np.concatenate([timing.cut(s)[0] for s in c['SECTORS']]); ya=np.concatenate([timing.cut(s)[1] for s in c['SECTORS']])
    grid=np.arange(P-0.0015,P+0.0015,4e-6); score=[]
    for q in grid:
        xx=((ta-T0)/q+.5)%1-.5; score.append(np.mean(ya[abs(xx*q)<0.01]) if (abs(xx*q)<0.01).sum()>20 else 9)
    P=grid[int(np.argmin(score))]
    # half-duration: where the folded profile returns within 15% of the depth to continuum
    x=((t-T0)/P+.5)%1-.5; x*=P; b=np.linspace(0,.4,81); k=np.digitize(abs(x),b)
    prof=np.array([np.median(y[k==i]) if (k==i).any() else 1 for i in range(1,81)])
    hd=b[np.argmax(prof>1-0.05*depth)]
    timing.P0,timing.T00=P,T0; timing.HW=1.45*hd; timing.WING=1.05*hd; timing.CORE=0.45*hd
    print(key,'P=%.7f T0=%.4f depth=%.2f halfdur=%.3f d'%(P,T0,depth,hd))
    d,_=timing.run('cut'); d['star']=key; out.append(d)
d=pd.concat(out); d.to_csv('control_times.csv',index=False,float_format='%.7f')
for key,g in d.groupby('star'):
    n=g.cycle.values; t=g.t.values; w=1/g.err.values
    A=np.vstack([np.ones_like(n),n]).T; cc=np.linalg.lstsq(A*w[:,None],t*w,rcond=None)[0]
    g=g.assign(oc=(t-A@cc)*1440,season=g.sector.map(SEASON))
    print(key,'N=%d chi2/dof=%.2f'%(len(g),((g.oc/(g.err*1440))**2).sum()/(len(g)-2)))
    for s,h in g.groupby('season'):
        x=h.t-h.t.mean(); p,cov=np.polyfit(x,h.oc,1,w=1/(h.err*1440),cov='unscaled')
        print('  %s n=%d oc=%+.2f+-%.2f slope=%+.2f+-%.2f min/100d'%(s,len(h),h.oc.mean(),h.oc.std()/np.sqrt(len(h)),p[0]*100,np.sqrt(cov[0,0])*100))
