"""Refit the public ground-based light curves with an OCCULTATION model (flat-bottomed trapezoid, no limb darkening).
Why: the observers fitted limb-darkened planet transits. For a body going behind the star the dip has a flat bottom, so neither their
'(Rp/R*)^2' nor their 'measured depth' (mid-transit value of the limb-darkened model) is the occultation depth.
F = (c0 + c1 t + c2 X [+ c3 X2]) * (1 - D*trap(t; Tc,T14,tau)), exposure smeared. Tc, T14, tau shared by all bands of a night; D per band.
Errors: residual-permutation (circular shifts, keeps correlated noise) + spread over detrending choices.  -> phot_ground.csv, phot_ground.png"""
import sys,os,itertools; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np,pandas as pd
from scipy.optimize import minimize
from phot_config import SCR,QA
E=SCR+'/exofop/'
def aij(f,det):
    d=pd.read_csv(E+f,sep='\t'); t=d['BJD_TDB'].values; y=d['rel_flux_T1'].values; e=d['rel_flux_err_T1'].values
    X={'time':t-np.median(t)}
    for k in ('AIRMASS','tot_C_cnts','Width_T1','X(FITS)_T1','Y(FITS)_T1','Sky/Pixel_T1'):
        if k in d: X[k]=d[k].values
    return t,y,e,X,float(np.median(d['EXPTIME']))/86400,det
def mus(f,refs,det):
    d=pd.read_csv(E+f,sep=r'\s+'); t=d['BJD_TDB'].values; y=d['flux_star_0'].values/sum(d[f'flux_star_{r}'].values for r in refs); X={'time':t-np.median(t),'AIRMASS':d.airmass.values,'xs':d.xshift.values,'ys':d.yshift.values,'sky':d.sky.values,'ent':d.sky_entropy.values}
    dt=np.median(np.diff(t)); return t,y,np.full(len(t),np.nan),X,dt,det
A='428703516/TIC428703516-01_'; B='369477998/TIC369477998-01_'; C='445522339/TIC445522339-01_20241031_LCO-SSO-M4_'
SETS={
 'TOI-5761 2024-09-09':dict(P=19.5422,obs={'g':(19.49,14.90),'i':(5.73,4.82)},b={'g':aij(A+'20240909_LCO-Teid-1m0_gp_measurements.tbl',('tot_C_cnts',)),'i':aij(A+'20240909_LCO-Teid-1m0_ip_measurements.tbl',('Width_T1',))},T0=2460562.6242,T14=3.45/24),
 'TOI-5761 2023-09-23':dict(P=19.5422,obs={'i':(6.00,5.05)},b={'i':aij(A+'20230923_LCO-McD-1m0_ip_measurements_12px.tbl',('AIRMASS',))},T0=2460210.8664,T14=3.45/24),
 'TOI-5307 2022-11-25':dict(P=5.298,obs={'g':(18.60,18.58),'r':(6.70,6.71),'i':(3.99,3.98),'z':(2.91,2.98)},b={b:mus(B+f'20221125_MuSCAT2_{n}_measurements.tbl',(1,),('AIRMASS',)) for b,n in (('g','g'),('r','r'),('i','i'),('z','z_s'))},T0=2459909.5110,T14=1.60/24),
 'TOI-5307 2022-12-11':dict(P=5.298,obs={'g':(16.91,16.13),'r':(6.09,5.87),'i':(3.41,3.31),'z':(3.38,3.32)},b={b:mus(B+f'20221211_MuSCAT2_{n}_measurements.tbl',(1,3),('AIRMASS',)) for b,n in (('g','g'),('r','r'),('i','i'),('z','z_s'))},T0=2459925.4053,T14=1.60/24),
 'TOI-6493 2024-10-31':dict(P=3.0667,obs={'g':(19.20,15.5),'r':(8.49,7.02),'i':(4.06,3.49),'z':(3.60,3.17)},b={b:aij(C+f'{n}_measurements.tbl',d) for b,n,d in (('g','gp',('AIRMASS','tot_C_cnts')),('r','rp',('X(FITS)_T1',)),('i','ip',('X(FITS)_T1',)),('z','zs',('tot_C_cnts',)))},T0=2460615.1556,T14=1.45/24),
}
SUB=(np.arange(7)-3)/7.
def trap(t,Tc,T14,tau,ex): 
    x=np.abs(t[:,None]+ex*SUB[None]-Tc); return np.clip((T14/2-x)/max(tau,1e-5)+0,0,1).mean(1)
def lin(b,q,det,y=None,w=None):
    t,yy,e,X,ex,_=b; y=yy if y is None else y; s=trap(t,*q,ex); c=[np.ones_like(t),X['time']]+[(X[k]-np.median(X[k]))/(np.std(X[k])+1e-12) for k in det if k!='time']; M=np.array(c).T
    # y = M c (1-D s)  -> linear in (c, D c0) to first order: y = M c - D c0 s
    Q=np.c_[M,-s]; sw=np.ones(len(t)) if w is None else w; p=np.linalg.lstsq(Q*sw[:,None],y*sw,rcond=None)[0]
    for _ in range(3):   # second-order: dip multiplies the full baseline
        base=M@p[:-1]; Q=np.c_[M,-s*base/p[0]]; p=np.linalg.lstsq(Q*sw[:,None],y*sw,rcond=None)[0]
    m=Q@p; return p[-1]/p[0],m,M@p[:-1]
def clean(b):
    t,y,e,X,ex,det=b; ok=np.isfinite(t*y)&(y>0); m=np.median(y[ok]); return tuple([t[ok],y[ok]/m,e[ok]/m,{k:v[ok] for k,v in X.items()},ex,det])
def fit(S,dets,ys=None,tau_fix=None,q0=None,mask=None):
    bands=list(S); W=S
    sig={}
    def cost(p,full=False):
        Tc,T14=p[0],p[1]; tau=tau_fix if tau_fix is not None else p[2]
        if tau<=0 or T14<=0.3*T140 or tau>T14/2: return 1e9
        c=0; out={}
        for b in bands:
            D,m,base=lin(W[b],(Tc,T14,tau),dets[b],None if ys is None else ys[b]); r=(W[b][1] if ys is None else ys[b])-m; s=SG[b]; c+=((r/s)**2).sum(); out[b]=(D,m,base,r)
        return (c,out) if full else c
    best=None
    starts=[(q0[0],q0[1],x) for x in ((tau_fix,) if tau_fix is not None else (.002,.006,.015,.03))] if q0 is not None else [(T0,T140*f,x) for f in (1,1.08) for x in ((tau_fix,) if tau_fix is not None else (.002,.006,.015,.03))]
    for s in starts:
        x0=np.array(s[:2] if tau_fix is not None else s); st=np.diag([.004,.006,.004][:len(x0)]); r=minimize(cost,x0,method='Nelder-Mead',options=dict(initial_simplex=np.vstack([x0,x0+st]),xatol=2e-5,fatol=.01,maxiter=600))
        if best is None or r.fun<best.fun: best=r
    c,o=cost(best.x,True); return best.x,c,o
rows=[]; keep={}
rng=np.random.default_rng(1)
for name,cfg in SETS.items():
    T0,T140=cfg['T0'],cfg['T14']; S={b:clean(v) for b,v in cfg['b'].items()}
    # robust per-point scatter from successive differences, used as weight
    SG={b:np.std(np.diff(S[b][1]))/2**.5 for b in S}
    # clip gross outliers against a first fit
    d0={b:S[b][5] for b in S}; q,c,o=fit(S,d0)
    for b in S:
        r=o[b][3]; k=np.abs(r-np.median(r))<4.5*1.4826*np.median(np.abs(r-np.median(r))); t,y,e,X,ex,det=S[b]; S[b]=(t[k],y[k],e[k],{a:v[k] for a,v in X.items()},ex,det)
    q,c,o=fit(S,d0); n=sum(len(S[b][0]) for b in S)
    # noise inflation from 10-min binned residuals (time-correlated noise)
    beta={}
    for b in S:
        r=o[b][3]; t=S[b][0]; i=((t-t.min())*144).astype(int); m=np.array([r[i==j].mean() for j in np.unique(i) if (i==j).sum()>=3]); nn=np.array([(i==j).sum() for j in np.unique(i) if (i==j).sum()>=3]); beta[b]=max(1,np.std(m)/np.sqrt(np.mean(r.var()/nn)))
    # profile in ingress time, all bands of the night together
    be=np.mean(list(beta.values())); red=c/(n-3-3*len(S)); prof=[]
    for tm in (.5,1,2,3,4,5,6,8,10,12,15,20,30,45,60,75):
        if tm/1440<q[1]/2: prof.append((tm,(fit(S,d0,tau_fix=tm/1440,q0=q)[1]-c)/red/be**2))
    # residual permutation for the depth errors (shape held at the best fit)
    D={b:[] for b in S}
    for b in S:
        r=o[b][3]; m=o[b][1]
        for sh in rng.integers(3,len(r)-3,200): D[b].append(lin(S[b],q,d0[b],y=m+np.roll(r,sh))[0])
    # detrending variants
    var={b:[] for b in S}
    for b in S:
        ks=[k for k in S[b][3] if k!='time' and np.isfinite(S[b][3][k]).all() and np.std(S[b][3][k])>0]
        for r_ in (0,1,2):
            for dd in itertools.combinations(ks,r_): var[b].append(lin(S[b],q,dd)[0])
    print(f'== {name}: Tc {q[0]:.5f} T14 {q[1]*24:.3f} h ingress {q[2]*1440:.1f} min  points {n} red.chi2 {red:.2f}')
    print('   ingress profile (min: dchi2, noise-corrected):',' '.join(f'{a:g}:{v:.1f}' for a,v in prof))
    for b in S:
        d=1e3*o[b][0]; e1=1e3*np.std(D[b]); v=1e3*np.array(var[b]); ob=cfg['obs'][b]
        print(f'   {b}: occultation depth {d:.2f} +- {e1:.2f} (perm) ppt | {len(v)} detrendings: median {np.median(v):.2f} range {v.min():.2f}-{v.max():.2f} sd {v.std():.2f} | observers: mid-transit {ob[0]} , (Rp/R*)^2 {ob[1]} | rms {1e3*np.std(o[b][3]):.2f} ppt n {len(S[b][0])} beta {beta[b]:.2f}')
        rows.append(dict(night=name,band=b,depth_ppt=d,err_perm=e1,det_median=np.median(v),det_sd=v.std(),err_total=np.hypot(e1,v.std()),obs_mid=ob[0],obs_k2=ob[1],Tc=q[0],T14_h=q[1]*24,ingress_min=q[2]*1440,rms_ppt=1e3*np.std(o[b][3]),n=len(S[b][0])))
    keep[name]=(q,S,o,prof)
pd.DataFrame(rows).to_csv(QA+'/phot_ground.csv',index=False,float_format='%.5f')
import pickle; pickle.dump({k:(q,{b:(S[b][0],S[b][1],o[b][1],o[b][2]) for b in S},p) for k,(q,S,o,p) in keep.items()},open(SCR+'/ground.pkl','wb'))
