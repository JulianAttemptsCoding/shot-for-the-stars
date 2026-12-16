"""Independent eclipse timing from Gaia DR4 epoch G photometry (2014-2020)."""
import numpy as np, pandas as pd
from scipy.optimize import least_squares
import timing
d=pd.read_csv('gaia_epoch.csv')
d=d[np.isfinite(d.g_flux)&(d.g_flux>0)]
d=d[d.transit_proc_flags==d.transit_proc_flags.mode()[0]] if False else d
tcb=d.g_obs_time.values+2455197.5
tdb=tcb-1.550519768e-8*(tcb-2443144.5003725)            # TCB -> TDB (days)
t=tdb-2457000.; f=d.g_flux.values; e=d.g_flux_error.values
_,tpl=timing.run('cut')
P=pd.read_csv('primary_times.csv').query("source=='cut'")
n=P.cycle.values; tt=P.t.values; w=1/P.err.values
lin=np.linalg.lstsq(np.vstack([np.ones_like(n),n]).T*w[:,None],tt*w,rcond=None)[0]
quad=np.linalg.lstsq(np.vstack([np.ones_like(n),n,n**2]).T*w[:,None],tt*w,rcond=None)[0]
cyc=np.round((t-lin[0])/lin[1])
pred_lin=lin[0]+lin[1]*cyc; pred_q=quad[0]+quad[1]*cyc+quad[2]*cyc**2
x=t-pred_lin
inecl=abs(x)<0.12
print('epochs',len(t),'within 0.12 d of primary:',inecl.sum(),' time range BTJD %.0f-%.0f'%(t.min(),t.max()))
# model: flux = F0*(1-D*(1-tpl(|x-dt|))) ; scan dt
def chi(dt):
    r=least_squares(lambda p:(p[0]*(1-p[1]*(1-tpl(np.abs(x-dt))))-f)/e,[np.median(f),1.0])
    return (r.fun**2).sum(),r.x
grid=np.arange(-40,40.01,0.25)/1440
c2=np.array([chi(g)[0] for g in grid])
best=grid[c2.argmin()]; cmin=c2.min()
# robust error: rescale by reduced chi2 of the best fit
dof=len(t)-3; s=cmin/dof
ok=grid[c2<=cmin+s]; lo,hi=ok.min(),ok.max()
mid_cyc=np.average(cyc[inecl])
print('reduced chi2 %.2f  best offset vs TESS linear: %+.1f min (1-sigma range %+.1f..%+.1f)'%(s,best*1440,lo*1440,hi*1440))
qoff=np.average((pred_q-pred_lin)[inecl])*1440
print('quadratic TESS ephemeris predicts %+.1f min at the in-eclipse Gaia epochs (mean cycle %.0f, BTJD %.0f)'%(qoff,mid_cyc,lin[0]+lin[1]*mid_cyc))
print('depth scale %.2f'%chi(best)[1][1])
pd.DataFrame(dict(offset_min=grid*1440,chi2=c2)).to_csv('gaia_scan.csv',index=False,float_format='%.3f')
for k in np.flatnonzero(inecl): print('  BTJD %.3f  x=%+.3f d  G flux ratio %.4f'%(t[k],x[k],f[k]/np.median(f)))

# honest errors: inflate so out-of-eclipse points (away from both eclipses) have reduced chi2 = 1
ph=((t-lin[0])/lin[1])%1
oot=(abs(ph-0.5)>0.06)&(ph>0.06)&(ph<0.94)
F0=np.median(f[oot]); infl=np.std((f[oot]-F0)/e[oot])
es=e*infl
print('error inflation %.2f (oot rms %.2f mmag)'%(infl,1086*np.std(f[oot]/F0)))
def chi_model(shift):  # shift: per-point offset (days) of eclipse centre from TESS-linear
    r=least_squares(lambda p:(p[0]*(1-p[1]*(1-tpl(np.abs(x-shift))))-f)/es,[F0,1.0])
    return (r.fun**2).sum()
dq=pred_q-pred_lin
c_lin=chi_model(0*x); c_q=chi_model(dq)
c_best=min(chi_model(0*x+g) for g in grid)
print('chi2: TESS linear %.1f | TESS quadratic (no free parameter) %.1f | best constant shift %.1f'%(c_lin,c_q,c_best))
c2s=np.array([chi_model(0*x+g) for g in grid]); ok=grid[c2s<=c2s.min()+1]
print('constant-shift 1-sigma range with inflated errors: %+.1f..%+.1f min (best %+.1f)'%(ok.min()*1440,ok.max()*1440,grid[c2s.argmin()]*1440))
for k in np.flatnonzero(inecl): print('  BTJD %8.2f quadratic shift %+.1f min'%(t[k],dq[k]*1440))

print('per-point residuals (sigma) for in-eclipse epochs, baseline/depth fixed from the quadratic fit:')
def resid(shift):
    r=least_squares(lambda p:(p[0]*(1-p[1]*(1-tpl(np.abs(x-shift))))-f)/es,[F0,1.0]); return r.fun,r.x
rl,pl=resid(0*x); rq,pq=resid(dq)
for k in np.flatnonzero(inecl|(abs(x)<0.15)):
    print('  BTJD %8.2f  x=%+.3f  lin %+6.1f  quad %+6.1f   model depth lin %.3f quad %.3f'%(t[k],x[k],rl[k],rq[k],1-tpl(abs(x[k])),1-tpl(abs(x[k]-dq[k]))))
print('fitted depth scale lin %.2f quad %.2f'%(pl[1],pq[1]))
print('chi2 without BTJD -9.7 point: lin %.1f quad %.1f'%((rl**2).sum()-rl[t.argmin()+0]**2 if False else (np.delete(rl,np.argmin(abs(t+9.744)))**2).sum(),(np.delete(rq,np.argmin(abs(t+9.744)))**2).sum()))

# Gaia timing points: scan the eclipse offset of each observing season separately
groups={'2015':(t<200),'2017':(t>700)&(t<900),'2019':(t>1600)&(t<1700)}
rows=[]
g2=np.arange(-60,60.01,0.25)/1440
for name,m in groups.items():
    sel=m&(abs(x)<0.15)
    c=[]
    for g in g2:
        sh=dq.copy(); sh[m]=g; c.append(chi_model(sh))
    c=np.array(c); ok=g2[c<=c.min()+1]; b=g2[c.argmin()]
    # width of the Delta chi2<=1 region; flag one-sided limits
    rows.append(dict(season=name,btjd=np.mean(t[sel]),cycle=np.mean(cyc[sel]),offset_min=b*1440,lo_min=ok.min()*1440,hi_min=ok.max()*1440,
                     n_near=int(sel.sum()),edge=bool(ok.min()<=g2[0] or ok.max()>=g2[-1])))
G=pd.DataFrame(rows); G.to_csv('gaia_offsets.csv',index=False,float_format='%.3f'); print(G.to_string())
