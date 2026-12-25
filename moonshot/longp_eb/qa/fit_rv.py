"""Own orbit fit to the Gaia DR4 epoch radial velocities alone (no TESS, no DR4 orbit prior) and comparison with the DR4 solutions.
1. blind period search: weighted Keplerian periodogram (circular + 2 harmonics) over 5-400 d;  2. least squares from many starts with free jitter;  3. MCMC errors."""
import numpy as np, pandas as pd, sys, os
from scipy.optimize import least_squares, minimize
from fit_common import *
E0=2457936.875   # J2017.5, the DR4 reference epoch (tested below against J2016.0)
def lnl(p,t,v,s):
    P,Tc,K,k,h,g,lj=p; e=k*k+h*h
    if e>=.95 or K<=0 or P<=0: return -np.inf
    w=np.arctan2(h,k); s2=s*s+np.exp(2*lj); r=v-rv(t,P,Tc,K,e,w,g); return -.5*np.sum(r*r/s2+np.log(2*np.pi*s2))-.5*(max(lj-np.log(30),0)**2+max(np.log(.01)-lj,0)**2)
def period_search(t,v,s,lo=5,hi=400):
    f=np.arange(1/hi,1/lo,1/(12*np.ptp(t))); W=1/(s*s+4); c0=np.sum(W*(v-np.average(v,weights=W))**2); b=[]
    for x in f:
        a=2*np.pi*x*(t-t.mean()); A=np.vstack([np.ones_like(t),np.cos(a),np.sin(a),np.cos(2*a),np.sin(2*a)]).T; q=np.sqrt(W); c,*_=np.linalg.lstsq(A*q[:,None],v*q,rcond=None); b.append(np.sum(W*(v-A@c)**2))
    b=np.array(b); return 1/f[np.argmin(b)],c0,b.min()
def mcmc(p0,args,n=60000,seed=1):
    """adaptive Metropolis, 4 chains, returns samples and Rhat"""
    rng=np.random.default_rng(seed); d=len(p0); C=[]
    for ch in range(4):
        sc=np.array([3e-3,.05,.3,.02,.02,.2,.2]); x=p0+rng.normal(size=d)*sc*.3; l=lnl(x,*args); cov=np.diag(sc**2); S=np.empty((n,d)); L=np.linalg.cholesky(cov); a=0
        for i in range(n):
            y=x+2.38/np.sqrt(d)*L@rng.normal(size=d); m=lnl(y,*args)
            if np.log(rng.random())<m-l: x,l=y,m; a+=1
            S[i]=x
            if i in (1500,4000,8000,14000): L=np.linalg.cholesky(np.cov(S[i//2:i].T)+1e-12*np.eye(d))
        C.append(S[20000:])
    C=np.array(C); m=C.mean(1); W=C.var(1).mean(0); B=m.var(0)*C.shape[1]; R=np.sqrt(((C.shape[1]-1)/C.shape[1]*W+B/C.shape[1])/W); return C.reshape(-1,d),R
if __name__=='__main__':
    D=load_rv(); O=pd.concat([pd.read_csv(os.path.join(LOC,'g_nss_two_body_orbit.csv'),dtype={'source_id':str}).assign(tab='main'),pd.read_csv(os.path.join(LOC,'g_nss_two_body_orbit_supp.csv'),dtype={'source_id':str}).assign(tab='supp')])
    out=[]
    for g,tic,Pn in STARS:
        d=D[(D.source_id==g)&D.ok]; t,v,s=d.t.values,d.v.values,d.s.values; Pb,c0,c1=period_search(t,v,s); best=None
        for P in {Pb,Pb*2}:
            for Tc in np.linspace(0,1,9)[:-1]:
                for k,h in ((.2,0),(-.2,0),(0,.5),(0,-.5),(.6,.2),(-.6,-.2),(-.6,.2),(.6,-.2)):
                    try: r=least_squares(lambda p:np.where(np.isfinite(p).all() and p[3]**2+p[4]**2<.95,(v-rv(t,p[0],p[1],p[2],min(p[3]**2+p[4]**2,.95),np.arctan2(p[4],p[3]),p[5]))/s,1e3),[P,t.mean()+Tc*P,np.ptp(v)/2,k,h,np.average(v,weights=1/s**2)],x_scale=[.01,1,2,.1,.1,1],max_nfev=300)
                    except Exception: continue
                    if best is None or r.cost<best.cost: best=r
        x=best.x.copy();
        if x[2]<0: x[2]*=-1; x[3]*=-1; x[4]*=-1
        chi=2*best.cost; q=minimize(lambda p:-lnl(p,t,v,s) if np.isfinite(lnl(p,t,v,s)) else 1e10,np.r_[x,np.log(.8)],method='Nelder-Mead',options=dict(maxiter=20000,maxfev=20000,xatol=1e-6,fatol=1e-6)); S,R=mcmc(q.x,(t,v,s))
        e=S[:,3]**2+S[:,4]**2; w=np.degrees(np.arctan2(S[:,4],S[:,3]))%360; w0=np.degrees(np.arctan2(q.x[4],q.x[3]))%360; w=(w-w0+180)%360-180+w0
        md=lambda a:(np.median(a),np.std(a)); rms=np.std(v-rv(t,q.x[0],q.x[1],q.x[2],q.x[3]**2+q.x[4]**2,np.arctan2(q.x[4],q.x[3]),q.x[5]))
        n=np.round((E0-np.median(S[:,1]))/np.median(S[:,0])); Tc=S[:,1]+n*S[:,0]
        row=dict(gaia=g,tic=tic,n=len(t),P_blind=Pb,P=md(S[:,0])[0],P_e=md(S[:,0])[1],K=md(S[:,2])[0],K_e=md(S[:,2])[1],e=md(e)[0],e_e=md(e)[1],w=md(w)[0],w_e=md(w)[1],gam=md(S[:,5])[0],jit=np.median(np.exp(S[:,6])),chi2=chi,dof=len(t)-6,rms=rms,Tc_J2017p5=md(Tc)[0],Tc_e=md(Tc)[1],Rmax=R.max())
        print(f"\nTIC {tic} n={len(t)} blind P {Pb:.3f} (chi2 {c0:.0f}->{c1:.0f}) | P {row['P']:.4f}+-{row['P_e']:.4f} K {row['K']:.2f}+-{row['K_e']:.2f} e {row['e']:.3f}+-{row['e_e']:.3f} w {row['w']:.1f}+-{row['w_e']:.1f} gam {row['gam']:.2f} jit {row['jit']:.2f} chi2 {chi:.1f}/{len(t)-6} rms {rms:.2f} Rhat {R.max():.3f} Tc {row['Tc_J2017p5']:.3f}+-{row['Tc_e']:.3f}",flush=True)
        for o in O[O.source_id==g].itertuples():
            wo=np.radians(o.arg_periastron); s_=''
            for nm,ep in (('J2017.5',2457936.875),('J2016.0',2457389.0)):
                T=tperi_to_tc(o.period,ep+o.t_periastron,o.eccentricity,wo); dn=np.round((row['Tc_J2017p5']-T)/o.period); s_+=f" {nm}: Tc-mine {T+dn*o.period-row['Tc_J2017p5']:+.2f} d"
            print(f"   DR4 {o.tab} {o.solution_type:20s} P {o.period:.4f}+-{o.period_error:.4f} K {o.semi_amplitude_primary:.2f}+-{o.semi_amplitude_primary_error:.2f} e {o.eccentricity:.3f}+-{o.eccentricity_error:.3f} w {o.arg_periastron:.1f}+-{o.arg_periastron_error:.1f}{s_}")
        out.append(row); np.save(os.path.join(LOC,f'rvchain_{tic}.npy'),S[::40].astype('f8'))
    pd.DataFrame(out).to_csv(os.path.join(QA,'fit_rv.csv'),index=False,float_format='%.6g')
