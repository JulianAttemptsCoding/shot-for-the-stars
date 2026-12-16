"""Joint ephemeris models: TESS primary minima (template fits) + Gaia DR4 season offsets."""
import numpy as np, pandas as pd
T=pd.read_csv('primary_times.csv').query("source=='cut'")
G=pd.read_csv('gaia_offsets.csv').query('not edge')
n=T.cycle.values; t=T.t.values; e=T.err.values
w=1/e; lin=np.linalg.lstsq(np.vstack([np.ones_like(n),n]).T*w[:,None],t*w,rcond=None)[0]
# Gaia points as times of minimum: linear prediction + measured offset, error = half the 1-sigma range
gn=np.round(G.cycle.values); gt=lin[0]+lin[1]*gn+G.offset_min.values/1440; ge=(G.hi_min-G.lo_min).values/2/1440
N=np.r_[n,gn]; TT=np.r_[t,gt]; E=np.r_[e,ge]; TESS=np.r_[np.ones(len(n),bool),np.zeros(len(gn),bool)]
def fit(cols,mask=None):
    m=np.ones(len(N),bool) if mask is None else mask
    A=np.vstack(cols).T[m]; W=1/E[m]
    c,*_=np.linalg.lstsq(A*W[:,None],TT[m]*W,rcond=None); r=(TT[m]-A@c)/E[m]
    return (r**2).sum(),c
base=[np.ones_like(N),N]
for lab,m in (('TESS only',TESS),('TESS+Gaia',None)):
    k=len(N) if m is None else TESS.sum()
    print(f'{lab:10s} N={k}  linear chi2={fit(base,m)[0]:.0f}  quadratic chi2={fit(base+[N**2],m)[0]:.0f}')
c2,cq=fit(base+[N**2])
print('quadratic: P=%.8f d, dP/dE=%.3e d/cycle, dP/dt=%.2e (%.2f s/yr)'%(cq[1],2*cq[2],2*cq[2]/cq[1],2*cq[2]/cq[1]*86400*365.25))
# Gaia predicted from TESS-only quadratic
_,ct=fit(base+[N**2],TESS)
for i in range(len(gn)):
    pl=lin[0]+lin[1]*gn[i]; pq=ct[0]+ct[1]*gn[i]+ct[2]*gn[i]**2
    print('  Gaia %s: observed %+.1f +- %.1f min, TESS-quadratic predicts %+.1f min (vs TESS linear)'%(G.season.values[i],(gt[i]-pl)*1440,ge[i]*1440,(pq-pl)*1440))
# circular light-travel-time scan
rows=[]
tt=lin[0]+lin[1]*N
for P3 in np.exp(np.linspace(np.log(300),np.log(40000),6000)):
    x=2*np.pi*tt/P3; c,cc=fit(base+[np.sin(x),np.cos(x)]); rows.append((P3,c,np.hypot(cc[2],cc[3])*1440))
R=pd.DataFrame(rows,columns=['P3_d','chi2','amp_min'])
R['a12sini_au']=R.amp_min/8.3167; R['fm']=R.a12sini_au**3/(R.P3_d/365.25)**2
R.to_csv('ltte_scan.csv',index=False,float_format='%.5g')
best=R.loc[R.chi2.idxmin()]
print('LTTE best: P3=%.0f d chi2=%.1f amp=%.2f min'%(best.P3_d,best.chi2,best.amp_min))
ok=R[R.chi2<R.chi2.min()+4]
print('Delta chi2<4 region: P3 %.0f-%.0f d (with gaps), amp %.1f-%.1f min, f(m3) %.4f-%.3f Msun'%(ok.P3_d.min(),ok.P3_d.max(),ok.amp_min.min(),ok.amp_min.max(),ok.fm.min(),ok.fm.max()))
print('dof:',len(N),'points; quadratic 3 params, LTTE 5 params; scale TESS errors by sqrt(chi2/dof)=%.2f'%np.sqrt(c2/(len(N)-3)))

# forward test: where the models put primary minima in 2027 (BTJD 4466 = 2027-03-01, 4648 = 2027-08-30)
t27=np.array([4466.,4647.]); n27=np.round((t27-lin[0])/lin[1])
P3=best.P3_d; x=lambda tt:2*np.pi*tt/P3
_,cl=fit(base+[np.sin(x(lin[0]+lin[1]*N)),np.cos(x(lin[0]+lin[1]*N))])
for tt,nn in zip(t27,n27):
    pl=lin[0]+lin[1]*nn; pq=cq[0]+cq[1]*nn+cq[2]*nn**2; tl=lin[0]+lin[1]*nn
    pt=cl[0]+cl[1]*nn+cl[2]*np.sin(x(tl))+cl[3]*np.cos(x(tl))
    print('cycle %d (BTJD %.1f): quadratic %+.1f min, LTTE %+.1f min vs TESS-linear'%(nn,pl,(pq-pl)*1440,(pt-pl)*1440))
print('ephemeris (TESS+Gaia quadratic): T_min = %.6f + %.8f*E + %.4e*E^2 (BTJD)'%tuple(cq))
