"""Independent ephemeris and dip shape for each system: chi2 of all events (smeared trapezoid + local baseline) on a (P,T0) grid, then (T14, ingress).
Best product per sector: SPOC 2-min > TESS-SPOC > QLP (Kepler: long cadence). Errors: bootstrap over events. -> phot_ephem.csv"""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from phot_lib import *; import pandas as pd
def best_product(k):
    if k.startswith('Kep'): return {('Kepler',s):v for s,v in load(k,'Kepler').items()}
    o={}
    for p in ('QLP','TSPOC','SPOC2'):
        for s,v in load(k,p).items(): o[s]=(p,v)
    return {(p,s):v for s,(p,v) in o.items()}
def prep(L,P,T0,W,order):
    """cut windows around each predicted dip and remove everything a polynomial can absorb (projection), so that a template fit is one dot product"""
    O=[]
    for key,(t,f,q,ex,cr) in L.items():
        g=q==0; t,f=t[g],f[g]
        for n in range(int(np.floor((t[0]-T0)/P)),int(np.ceil((t[-1]-T0)/P))+1):
            tc=T0+n*P; a,b=np.searchsorted(t,[tc-W,tc+W])
            if b-a<8: continue
            x=t[a:b]-tc
            if (np.abs(x)<W/5).sum()<2 or (x<-W/2).sum()<3 or (x>W/2).sum()<3: continue
            y=f[a:b]/np.median(f[a:b]); r=y-np.polyval(np.polyfit(x,y,2),x); s=1.4826*np.median(np.abs(r)); k=np.abs(r)<6*max(s,1e-9)
            x,y=x[k],y[k]; s=1.4826*np.median(np.abs(np.diff(y)))/2**.5
            O.append((n,x,y,max(s,1e-6),ex,key))
    return O
def scan(O,Ps,Ts,P,T0,T14,tau,order,W,nref):
    """returns arrays (num, den) per event: dchi2 = num^2/den, depth = num/den"""
    N=np.zeros((len(O),len(Ps),len(Ts))); Dn=np.zeros_like(N)
    for i,(n,x,y,s,ex,_) in enumerate(O):
        V=np.vander(x/W,order+1); Q,_r=np.linalg.qr(V); yr=y-Q@(Q.T@y)
        for a,p in enumerate(Ps):
            for b,t0 in enumerate(Ts):
                g=shape(x-((t0-T0)+(n-nref)*(p-P)),T14,tau,ex); gr=g-Q@(Q.T@g); N[i,a,b]=-(gr@yr)/s**2; Dn[i,a,b]=(gr@gr)/s**2
    return N,Dn
if __name__=='__main__':
    rows=[]; rng=np.random.default_rng(0)
    WW={'Kepler-1541':(.30,2),'TOI-5761':(.42,1),'TOI-5307':(.20,2),'TOI-6493':(.18,2),'CTOI-290048573':(.075,2),'TIC-238067278':(.36,2)}
    for k in (sys.argv[1:] or T):
        c=T[k]; W,order=WW[k]; L=best_product(k); P,T0,T14=c['P'],c['T0'],c['dur']/24; tau=.004
        O=prep(L,P,T0,W,order); ns=np.array([o[0] for o in O]); nref=int(np.median(ns)); span=np.ptp(ns)
        for it in range(3):
            hp=(T14*.8/max(span,1)*2)/(1.5**it); ht=T14*.6/(1.5**it); Ps=P+np.linspace(-hp,hp,25); Ts=T0+np.linspace(-ht,ht,25)
            if it>0: Ps=P+np.linspace(-hp/3,hp/3,25); Ts=T0+np.linspace(-ht/3,ht/3,25)
            N,D=scan(O,Ps,Ts,P,T0,T14,tau,order,W,nref); S=N.sum(0); E=D.sum(0); X=np.where(S>0,S**2/E,0); a,b=np.unravel_index(X.argmax(),X.shape)
            P2,T2=Ps[a],Ts[b]; T0c=T2-0; 
            # keep windows referenced to the new ephemeris (T0 at epoch 0 so that epoch nref is at T2)
            P_old,T_old=P,T0; P=P2; T0=T2+nref*(P_old-P2); O=prep(L,P,T0,W,order); ns=np.array([o[0] for o in O])
            # shape
            G=[(T14*u,w) for u in np.linspace(.6,1.5,37) for w in np.array([.5,1,2,3,5,8,12,18,25,35,50,70])/1440 if w<=T14*u/2]
            Z=[]
            for u,w in G:
                n_,d_=scan(O,[P],[T0],P,T0,u,w,order,W,nref); Z.append((n_.sum()**2/d_.sum() if n_.sum()>0 else 0,u,w,n_.sum()/d_.sum()))
            Z=np.array(Z); j=Z[:,0].argmax(); T14,tau=Z[j,1],Z[j,2]
        # bootstrap over events for P,T0 (at the best shape)
        hp=T14*.5/max(np.ptp(ns),1)*1.; Ps=P+np.linspace(-hp,hp,41); Ts=T0+np.linspace(-T14*.25,T14*.25,41); nref=int(np.median(ns)); N,D=scan(O,Ps,Ts,P,T0,T14,tau,order,W,nref); B=[]
        for _ in range(400):
            w=rng.multinomial(len(O),np.ones(len(O))/len(O)); S=np.tensordot(w,N,1); E=np.tensordot(w,D,1); X=np.where(S>0,S**2/E,0); a,b=np.unravel_index(X.argmax(),X.shape); B.append((Ps[a],Ts[b]))
        B=np.array(B); nb=nref; prof={round(w*1440,1):round(float(Z[:,0].max()-Z[Z[:,2]==w][:,0].max()),1) for w in sorted(set(Z[:,2]))}; durp={round(u*24,2):round(float(Z[:,0].max()-Z[Z[:,1]==u][:,0].max()),1) for u in sorted(set(Z[:,1]))}
        Tb=T0+nref*P
        dT=((c['T0']-T0+P/2)%P-P/2)*24*60; drift=(c['P']-P)*(ns.max()-ns.min())*24*60
        print(f'== {k}: {len(O)} events, P {P:.6f} +- {B[:,0].std():.6f}, T(mid epoch {nref}) {Tb:.4f} +- {B[:,1].std():.4f}, T0 {T0:.4f} | note P {c["P"]} T0 off by {dT:+.1f} min at epoch 0; period difference accumulates {drift:+.1f} min over the data')
        print(f'   T14 {T14*24:.2f} h, ingress {tau*1440:.1f} min, depth {1e6*Z[j,3]:.0f} ppm, dchi2 {Z[j,0]:.0f}\n   dchi2 by ingress (min): {prof}\n   dchi2 by T14 (h): {durp}')
        rows.append(dict(sys=k,P=P,eP=B[:,0].std(),Tmid=Tb,eT=B[:,1].std(),epoch_mid=nref,T0=T0,T14_h=T14*24,ingress_min=tau*1440,depth=1e6*Z[j,3],n_events=len(O)))
    f=QA_=os.path.dirname(os.path.abspath(__file__))+'/phot_ephem.csv'; d=pd.DataFrame(rows)
    if os.path.exists(f): o=pd.read_csv(f); d=pd.concat([o[~o.sys.isin(d.sys)],d])
    d.to_csv(f,index=False,float_format='%.7f')
