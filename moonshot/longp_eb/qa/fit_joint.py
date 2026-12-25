"""Own joint fit: TESS primary + secondary eclipses and Gaia DR4 epoch velocities. Nothing is imported from the project.
usage: fit_joint.py <light-curve folder> <tic>   (run with the venv python: needs numba)
Free: Tc,P,k,b,K,sqrt(e)cosw,sqrt(e)sinw,M1,R1,u1,u2,gamma,ln jitter,companion/primary light. Quadratic baseline per eclipse solved linearly at each step.
Runs: ref (SAP corrected with CROWDSAP; QLP only where TESS-SPOC misses the eclipse), qlp, pdc, ldfix (0.30,0.22 as in the note), note (FLAME priors 7%/5%, dark companion, no secondary, fixed limb darkening)."""
import sys,os,json,re,numpy as np,pandas as pd,warnings,requests; warnings.filterwarnings('ignore')
from numba import njit; from astropy.io import fits; from scipy.optimize import minimize
import math
HERE=os.path.dirname(os.path.abspath(__file__)); LOC=os.path.normpath(HERE+'/../../../.moonshot-local/longp_fit')
G=6.6743e-11; MS=1.98841e30; RS=6.957e8; DAY=86400.
#        gaia id, T0 (BTJD, from fit_dips.py), P start
ST={466336052:('2701727810087638016',3557.68,32.1387),34308477:('3192336529831629056',1442.70,49.3167),115944079:('5004789157961968640',1374.58,30.4783),149847663:('5089212645744372992',1431.02,31.54),
    320687387:('6641131183310690432',1678.72,29.7738),231005575:('4912474299133826560',1397.80,61.777),
    46744354:('2996021717990627328',2226.30,43.0623),389013422:('5194904540995596544',2339.44,39.5426),67669587:('5028374919329160320',2118.99,70.0903),198362901:('1432286209266157696',3584.84,36.1618)}
PSIG={67669587:.035}   # one eclipse only: Gaia period as a prior
X,Wg=np.polynomial.legendre.leggauss(32); TH=(X+1)*np.pi/2; WT=Wg*np.pi/2
@njit(cache=True,fastmath=True)
def nu_of(M,e):
    M=(M+math.pi)%(2*math.pi)-math.pi; E=M+e*math.sin(M)/(1-math.sin(M+e)+math.sin(M)+1e-9) if e>.5 else M+e*math.sin(M)
    if abs(E)>math.pi: E=math.copysign(3.,M)
    for _ in range(40):
        d=(E-e*math.sin(E)-M)/(1-e*math.cos(E)); d=max(-1.,min(1.,d)); E-=d
        if abs(d)<1e-10: break
    return 2*math.atan2(math.sqrt(1+e)*math.sin(E/2),math.sqrt(1-e)*math.cos(E/2))
@njit(cache=True,fastmath=True)
def M_of(nu,e):
    E=2*math.atan2(math.sqrt(1-e)*math.sin(nu/2),math.sqrt(1+e)*math.cos(nu/2)); return E-e*math.sin(E)
@njit(cache=True,fastmath=True)
def blocked(z,k,u1,u2,TH,WT):
    """fraction of a quadratically limb-darkened disc (radius 1) hidden by a dark disc of radius k at distance z: ring integral"""
    if z>=1+k: return 0.
    n=math.pi*(1-u1/3-u2/6); f=0.; lo=abs(z-k); hi=min(1.,z+k)
    if k>z:
        a=min(1.,k-z); m=math.sqrt(max(0.,1-a*a)); f+=2*math.pi*((1-u1-u2)*a*a/2+(u1+2*u2)*(1-m**3)/3-u2*(a*a/2-a**4/4))
        if k-z>=1: return 1.
    if hi>lo:
        c=(hi+lo)/2; h=(hi-lo)/2
        for i in range(TH.size):
            r=c-h*math.cos(TH[i]); mu=math.sqrt(max(0.,1-r*r)); q=(r*r+z*z-k*k)/(2*r*z+1e-15); q=max(-1.,min(1.,q)); f+=WT[i]*h*math.sin(TH[i])*2*r*math.acos(q)*(1-u1*(1-mu)-u2*(1-mu)**2)
    return f/n
@njit(cache=True,fastmath=True)
def hidden(z,k):
    """fraction of the companion's (uniform) disc hidden behind the star"""
    if z>=1+k: return 0.
    if z<=abs(1-k): return min(1.,1/k**2)
    a=math.acos((z*z+k*k-1)/(2*z*k)); b=math.acos((z*z+1-k*k)/(2*z)); return (k*k*a+b-.5*math.sqrt(max(0.,(-z+k+1)*(z+k-1)*(z-k+1)*(z+k+1))))/(math.pi*k*k)
@njit(cache=True,fastmath=True)
def solve(P,k,b,K,e,w,M1,R1):
    M2=.3; ci=0.; aR=30.; c=(2*math.pi*G/(P*DAY))**(1/3)*MS**(1/3)/1e3/math.sqrt(1-e*e)
    for _ in range(40):
        aR=(G*(M1+M2)*MS*(P*DAY)**2/(4*math.pi**2))**(1/3)/(R1*RS); ci=b*(1+e*math.sin(w))/(aR*(1-e*e))
        if ci>=1: return -1.,aR,ci
        n=K/(c*math.sqrt(1-ci*ci))*(M1+M2)**(2/3)
        if abs(n-M2)<1e-9: M2=n; break
        M2=n
        if M2>20: return -1.,aR,ci
    return M2,aR,ci
@njit(cache=True,fastmath=True)
def lnp(p,t,y,s,ev,x,dt,ns,cr,nev,tv,v,sv,pr,sg,TH,WT,out,mode):
    """mode 1: also write the model light curve (with baseline) into out"""
    Tc,P,k,b,K,A,B,M1,R1,u1,u2,g,lj,l2=p; e=A*A+B*B
    if e>=.93 or k<=.02 or k>.8 or b<0 or b>1+k or K<=0 or M1<=.3 or R1<=.2 or u1<0 or u2<-.1 or u1+u2>1 or lj<-4.6 or lj>3.5 or l2<0: return -1e300
    w=math.atan2(B,A); M2,aR,ci=solve(P,k,b,K,e,w,M1,R1)
    if M2<0: return -1e300
    si2=1-ci*ci; M0=M_of(math.pi/2-w,e); L=0.
    for i in range(p.size):
        if sg[i]>0: L-=.5*((p[i]-pr[i])/sg[i])**2
    j2=math.exp(2*lj)
    for i in range(tv.size):
        nu=nu_of(2*math.pi*(tv[i]-Tc)/P+M0,e); r=v[i]-g-K*(math.cos(nu+w)+e*math.cos(w)); q=sv[i]**2+j2; L-=.5*(r*r/q+math.log(q))
    ng=260; z0=max(0.,b-.06); hz=(1+k-z0)/(ng-1); T=np.empty(ng)
    for i in range(ng): T[i]=blocked(z0+i*hz,k,u1,u2,TH,WT)
    N=np.zeros((nev,3,3)); H=np.zeros((nev,3)); F=np.empty(t.size)
    for i in range(t.size):
        f=0.
        for j in range(ns[i]):
            nu=nu_of(2*math.pi*(t[i]+dt[i]*((j+.5)/ns[i]-.5)-Tc)/P+M0,e); r=aR*(1-e*e)/(1+e*math.cos(nu)); sn=math.sin(nu+w); z=r*math.sqrt(max(0.,1-sn*sn*si2))
            if z<1+k:
                if sn>0: q=max(0.,(z-z0)/hz); a=min(int(q),ng-2); f+=T[a]+(q-a)*(T[a+1]-T[a])
                else: f+=l2*hidden(z,k)
        F[i]=1-cr[i]/(1+l2)*f/ns[i]; W=1/s[i]**2; q0=F[i]; m=ev[i]; xs=(1.,x[i],x[i]*x[i])
        for a in range(3):
            H[m,a]+=W*y[i]*q0*xs[a]
            for c in range(3): N[m,a,c]+=W*q0*q0*xs[a]*xs[c]
    C=np.empty((nev,3))
    for m in range(nev): C[m]=np.linalg.solve(N[m],H[m])
    for i in range(t.size):
        m=ev[i]; mod=F[i]*(C[m,0]+C[m,1]*x[i]+C[m,2]*x[i]**2); L-=.5*((y[i]-mod)/s[i])**2
        if mode==1: out[i]=mod
    return L
@njit(cache=True)
def chain(p,L,n,seed,a):
    np.random.seed(seed); d=p.size; S=np.empty((n,d)); l=lnp(p,*a); acc=0
    for i in range(n):
        q=p+L@np.random.normal(0,1,d)
        m=lnp(q,*a)
        if math.log(np.random.random())<m-l: p=q; l=m; acc+=1
        S[i]=p
    return S,acc/n
def lc(D,L,tic,pipe,flux):
    """{sector: (t,f,exposure in days,crowding)}"""
    o={}
    for r in L[(L.tic==tic)&(L.provenance_name==pipe)&L.file.str.endswith(('_lc.fits','llc.fits'))].itertuples():
        h=fits.open(D+'/'+r.file)[1]; d=h.data; f=np.array(d['PDCSAP_FLUX' if flux=='PDC' else 'SAP_FLUX'],float); t=np.array(d['TIME'],float); ok=np.isfinite(t*f)&(d['QUALITY']==0)&(f>0); t,f=t[ok],f[ok]/np.median(f[ok]); ex=np.median(np.diff(t))
        if ex<.005: b=np.floor(t*144).astype(int); _,i=np.unique(b,return_inverse=True); n=np.bincount(i); t,f=np.bincount(i,t)/n,np.bincount(i,f)/n; ex=1/144
        o[int(r.sequence_number)]=(t,f,ex,(h.header.get('CROWDSAP') or 1.) if flux!='PDC' else 1.)
    return o
def flat(x,y,half):
    """light outside the eclipse is a smooth parabola: scatter around it below 2.5 times the point-to-point noise"""
    m=np.abs(x)>half*.45
    if m.sum()<8: return False
    x,y=x[m]/half,y[m]/np.median(y[m]); d=np.diff(y); return np.std(y-np.polyval(np.polyfit(x,y,2),x))<2.5*1.48*np.median(np.abs(d-np.median(d)))/2**.5+2e-4
def build(sets,T0,P,off,half,need=6,keep=None):
    """points within half days of T0+off+nP, first pipeline in sets that covers the eclipse centre"""
    R=[]
    for sec in sorted({s for q in sets for s in q}):
        for q in sets:
            if sec not in q: continue
            t,f,ex,c=q[sec]; hit=False
            for n in range(int(np.floor((t[0]-T0-off)/P)),int(np.ceil((t[-1]-T0-off)/P))+1):
                C=T0+off+n*P; u=np.abs(t-C)<half; core=np.abs(t-C)<half*.35
                if core.sum()>=need*(1 if ex>.01 else 2) and u.sum()>=12 and flat(t[u]-C,f[u],half): R.append((sec,n,t[u],f[u]/np.median(f[u]),ex,c,C)); hit=True
            if hit: break
    k=int(os.environ.get('MAXEV','6')); return R if len(R)<=k else [R[i] for i in np.linspace(0,len(R)-1,k).round().astype(int)]
def pack(R,half):
    t=np.concatenate([r[2] for r in R]); y=np.concatenate([r[3] for r in R]); ev=np.concatenate([np.full(len(r[2]),i) for i,r in enumerate(R)]); x=np.concatenate([(r[2]-r[6])/half for r in R]); dt=np.concatenate([np.full(len(r[2]),r[4]) for r in R]); cr=np.concatenate([np.full(len(r[2]),r[5]) for r in R])
    s=np.concatenate([np.full(len(r[2]),max(1.48*np.median(np.abs(np.diff(r[3])-np.median(np.diff(r[3]))))/2**.5,8e-5)) for r in R]); return t,y,s,ev.astype(np.int64),x,dt,np.where(dt>.01,7,3).astype(np.int64),cr,len(R)
def mamajek():
    f=LOC+'/mamajek.txt'
    if not os.path.exists(f): open(f,'w',encoding='utf-8').write(requests.get('https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt',timeout=60).text)
    L=open(f,encoding='utf-8').read().splitlines(); h=[x for x in L if x.startswith('#SpT')][0].split(); o=[]
    for x in L[L.index([x for x in L if x.startswith('#SpT')][0])+1:]:
        if x.startswith('#'): break
        c=x.split()
        try: o.append([float(re.sub(r'[^\d.+-]','',c[h.index(n)]) ) for n in ('Teff','BCv','V-Ks')])
        except Exception: pass
    o=np.array(o); return o[np.argsort(o[:,0])]
def bhac(age=5.0):
    T=open(LOC+'/../bhac.txt').read(); b=re.split(r'!\s+t \(Gyr\) =\s+',T)[1:]; b=min(b,key=lambda q:abs(float(q.split()[0])-age)); return np.array([[float(v) for v in l.split()] for l in b.splitlines() if re.match(r'^\s*[01]\.\d+\s',l) and len(l.split())>=9])
def claret(teff,logg):
    d=[l.split('\t') for l in open(LOC+'/claret.tsv') if re.match(r'^\s*\d+\t',l)]; a=np.array([[float(r[i]) for i in (1,2,3,5,6)] for r in d if r[-2].strip()=='q' and r[-1].strip()=='PC'or r[-2].strip()=='r']); a=a[a[:,2]==0]
    w=np.exp(-.5*(((a[:,0]-logg)/.25)**2+((a[:,1]-teff)/80)**2)); return (w@a[:,3])/w.sum(),(w@a[:,4])/w.sum()
if __name__=='__main__':
    NS=int(os.environ.get('NS','2500')); ONLY=os.environ.get('RUNS','qlp,pdc,ldfix,note').split(',')
    D,tic=sys.argv[1],int(sys.argv[2]); gid,T0,P=ST[tic]; L=pd.read_csv(D+'/products.csv'); rng=np.random.default_rng(tic)
    pre='g_' if tic not in (320687387,231005575) else 'c_'; ap=pd.read_csv(LOC+f'/{pre}ap_xp.csv',dtype={'source_id':str}).set_index('source_id').loc[gid]; sp=pd.read_csv(LOC+f'/{pre}ap_rvs.csv',dtype={'source_id':str}).set_index('source_id').loc[gid]
    J={int(x['ID']):x for x in json.load(open(LOC+'/tic.json'))}
    if tic==231005575: J[tic]=json.load(open(LOC+'/tic_231005575.json'))
    q=J[tic]; plx={466336052:(3.0242,.0095),34308477:(2.6211,.0113),115944079:(2.3726,.0105),149847663:(3.2756,.0682),320687387:(2.97654,.012),231005575:(2.761452,.012),46744354:(3.6432,.0102),389013422:(5.0494,.0072),67669587:(8.5057,.0159),198362901:(2.0555,.0053)}[tic]
    # own primary radius: absolute Ks + bolometric correction (Pecaut & Mamajek table), companion light removed with BHAC15
    te=np.array([ap.teff_gspphot,sp.teff_gspspec_calib,q['Teff']],float); te=te[np.isfinite(te)]; teff=np.mean(te); eT=max(np.std(te),100); mm=mamajek(); bh=bhac(); mk=q['Kmag']+5*np.log10(plx[0]/100)-.01
    m2g={466336052:.27,34308477:.28,115944079:.36,149847663:.48,320687387:.092,231005575:.128,46744354:.238,389013422:.268,67669587:.373,198362901:.389}[tic]; l2k=10**(-.4*(np.interp(m2g,bh[:,0],bh[:,8])-mk)); mk1=mk+2.5*np.log10(1+l2k)
    def Rsed(T,m): bc=np.interp(T,mm[:,0],mm[:,1]+mm[:,2]); return 10**(-.2*(m+bc-4.74))*(5772/T)**2
    r1=Rsed(teff,mk1); eR=np.hypot(np.hypot((Rsed(teff+eT,mk1)-Rsed(teff-eT,mk1))/2/r1,plx[1]/plx[0]),np.hypot(.46*.025,.02))*r1
    ms=np.array([ap.mass_flame,sp.mass_flame_spec,q['mass']],float); ms=ms[np.isfinite(ms)]; m1=np.mean(ms); eM=max(.07*m1,np.std(ms)); u=claret(teff,ap.logg_gspphot)
    t2=np.interp(m2g,bh[:,0],bh[:,1]); bb=lambda T:1/np.expm1(14388/.8/T); r2g=np.interp(m2g,bh[:,0],bh[:,4]); l2=.55*(r2g/r1)**2*bb(t2)/bb(teff)
    f=pd.read_csv(LOC+('/epoch_rv8.csv' if pre=='g_' else '/epoch_ctl.csv'),dtype={'source_id':str}); f=f[(f.source_id==gid)&(f.rv_validity_flag.astype(str).str.lower()=='true')&(f.rv_outlier_condition.fillna(0)==0)]; tv,v,sv=f.obs_time_rv.values+2455197.5-2457000,f.radial_velocity.values,f.radial_velocity_error.values
    best=(1e99,)
    for e in np.arange(.02,.86,.04):          # RV-only start at the eclipse ephemeris
        for w in np.arange(0,2*np.pi,.12):
            nu=np.array([nu_of(2*np.pi*(a-T0)/P+M_of(np.pi/2-w,e),e) for a in tv]); c=np.cos(nu+w)+e*np.cos(w); A=np.vstack([np.ones_like(c),c]).T/np.hypot(sv,1)[:,None]; z,*_=np.linalg.lstsq(A,v/np.hypot(sv,1),rcond=None); chi=np.sum((v/np.hypot(sv,1)-A@z)**2)
            if z[1]>0 and chi<best[0]: best=(chi,e,w,z[1],z[0])
    _,e0,w0,K0,g0=best
    dat={(p,f):lc(D,L,tic,p,f) for p,f in (('TESS-SPOC','SAP'),('TESS-SPOC','PDC'),('QLP','SAP'))}; ts,pdc,qlp=dat.values()
    n14=lambda k,b,e,w,aR:P/np.pi*np.sqrt(max((1+k)**2-b*b,.05))/aR*np.sqrt(1-e*e)/(1+e*np.sin(w)); aR=solve(P,.2,.2,K0,e0,w0,m1,r1)[1]; half=max(.7,.8*n14(.25,.2,e0,w0,aR)+.3)
    prm=lambda:np.array([T0,P,r2g/r1,.3,K0,np.sqrt(e0)*np.cos(w0),np.sqrt(e0)*np.sin(w0),m1,r1,u[0],u[1],g0,.0,l2])
    pri=np.array([0,0,0,0,0,0,0,m1,r1,u[0],u[1],0,0,l2]); sig=np.array([0,0,0,0,0,0,0,eM,eR,.08,.08,0,0,l2*.8]); pri[1],sig[1]=(P,PSIG[tic]) if tic in PSIG else (0,0)
    def fit(R,pri,sig,p0,n,C0=None,tag=''):
        t,y,s,ev,x,dt,ns,cr,nev=pack(R,1.); x=(t-np.array([r[6] for r in R])[ev])/np.array([np.ptp(r[2])/2 for r in R])[ev]; o=np.zeros(t.size); mk=lambda s:(t,y,s,ev,x,dt,ns,cr,nev,tv,v,sv,pri,sig,TH,WT,o,0); fx=np.array([sig[i]==1e-9 for i in range(14)]); sc=np.where(fx,0,np.array([.01,2e-4,.01,.15,.4,.05,.05,.05,.04,.03,.03,.3,.2,l2*.3])); sg=sig.copy(); sg[fx]=0; pr=pri; bst=None
        mk=lambda s:(t,y,s,ev,x,dt,ns,cr,nev,tv,v,sv,pr,sg,TH,WT,o,0); opt=[]
        for bb0 in ((.15,.5,.8) if C0 is None else (p0[3],)):
            z=p0.copy(); z[3]=bb0; z[fx]=pri[fx]; fr=~fx
            def fn(a): q=z.copy(); q[fr]=a*sc[fr]; r=lnp(q,*mk(s)); return 1e12 if r<-1e200 else -r
            a=z[fr]/sc[fr]
            for _ in range(2): m=minimize(fn,a,method='Nelder-Mead',options=dict(maxfev=5000,maxiter=5000,initial_simplex=np.vstack([a]+[a+np.eye(a.size)[i]*2 for i in range(a.size)]),xatol=1e-3,fatol=1e-3)); a=m.x
            q=z.copy(); q[fr]=a*sc[fr]; opt.append((m.fun,q)); bst=min(opt,key=lambda c:c[0])
        p=bst[1]; a=list(mk(s)); a[-1]=1; lnp(p,*a); r=y-o; s2=s.copy(); bet=[]
        for i in range(nev):                   # error per eclipse = rms of residuals times red-noise factor at 1.5 h
            u=ev==i; rr=r[u]; rr=rr[np.abs(rr)<5*1.48*np.median(np.abs(rr))+1e-9]; nb=max(2,int(round(.0625/dt[u][0]))); m=len(rr)//nb; be=max(1.,np.std(rr[:m*nb].reshape(m,nb).mean(1))*np.sqrt(nb)/np.std(rr)) if m>3 else 1.; s2[u]=np.std(rr)*be; bet.append((np.std(rr)*1e6,be))
        s2=np.where(np.abs(r)>5*s2,1.,s2); fr=~fx; import emcee   # ensemble sampler, walkers started around every optimum within 12 in ln L of the best
        A2=mk(s2); full=lambda a:np.where(fx,pri,np.put_along_axis(zz:=np.zeros(14),np.where(fr)[0],a,0) or zz); f_=lambda a:(lambda r:-np.inf if r<-1e200 else r)(lnp(full(a),*A2))
        ops=[q for l,q in opt if l<bst[0]+12]; nw=44; Z=[]
        while len(Z)<nw:
            q=ops[len(Z)%len(ops)][fr]+rng.normal(0,.35,fr.sum())*sc[fr]
            if np.isfinite(f_(q)): Z.append(q)
        es=emcee.EnsembleSampler(nw,int(fr.sum()),f_,moves=[(emcee.moves.DEMove(),.7),(emcee.moves.DESnookerMove(),.1),(emcee.moves.StretchMove(),.2)]); es.run_mcmc(np.array(Z),n); ch=es.get_chain(discard=n//3); ac=es.acceptance_fraction.mean(); tau=emcee.autocorr.integrated_time(ch,quiet=True).max()
        h=ch.shape[0]//2; g_=np.array([ch[:h].reshape(-1,fr.sum()),ch[h:].reshape(-1,fr.sum())]); shift=np.abs(g_[0].mean(0)-g_[1].mean(0))/g_.std(1).mean(0); Rh=shift.max(); print(f'      steps {n}, longest autocorrelation {tau:.0f} steps, independent samples ~{ch.shape[0]*nw/tau:.0f}, largest drift between halves {Rh:.2f} sigma',flush=True)
        S=np.array([full(a) for a in ch[::max(1,ch.shape[0]//400)].reshape(-1,fr.sum())])
        p=S[np.argmax([lnp(q,*mk(s2)) for q in S[::10]])*10]; a=list(mk(s2)); a[-1]=1; lnp(p,*a); d=np.array([solve(q[1],q[2],q[3],q[4],q[5]**2+q[6]**2,np.arctan2(q[6],q[5]),q[7],q[8]) for q in S]); return S,d,Rh,ac,bet,np.cov(S.T),(t,y,s2,ev,o.copy(),p)
    rowf=lambda S,d,nm,N1,N2,Rh:dict(tic=tic,run=nm,N_prim=N1,N_sec=N2,M2=np.median(d[:,0]),M2_e=np.std(d[:,0]),R2=np.median(S[:,2]*S[:,8]),R2_e=np.std(S[:,2]*S[:,8]),k=np.median(S[:,2]),k_e=np.std(S[:,2]),b=np.median(S[:,3]),b_lo=np.percentile(S[:,3],16),b_hi=np.percentile(S[:,3],84),inc=np.median(np.degrees(np.arccos(d[:,2]))),M1=np.median(S[:,7]),M1_e=np.std(S[:,7]),R1=np.median(S[:,8]),R1_e=np.std(S[:,8]),P=np.median(S[:,1]),P_e=np.std(S[:,1]),T0=np.median(S[:,0]),T0_e=np.std(S[:,0]),K=np.median(S[:,4]),K_e=np.std(S[:,4]),e=np.median(S[:,5]**2+S[:,6]**2),e_e=np.std(S[:,5]**2+S[:,6]**2),w=np.degrees(np.arctan2(np.median(S[:,6]),np.median(S[:,5])))%360,l2=np.median(S[:,13]),l2_e=np.std(S[:,13]),u1=np.median(S[:,9]),u2=np.median(S[:,10]),jit=np.median(np.exp(S[:,12])),Rhat=Rh)
    out=[]; R=build([ts,qlp],T0,P,0.,half); S,d,Rh,ac,bet,C,m=fit(R,pri,sig,prm(),NS)
    # secondary: predicted offset from the primary-only fit, then a scan for a common dip in that range
    ee=S[::20,5]**2+S[::20,6]**2; ww=np.arctan2(S[::20,6],S[::20,5]); off=np.array([S[::20][i,1]*(((M_of(-np.pi/2-a,b)-M_of(np.pi/2-a,b))%(2*np.pi))/2/np.pi) for i,(a,b) in enumerate(zip(ww,ee))]); om,os_=np.median(off),max(np.std(off),.05); Pm,Tm=np.median(S[:,1]),np.median(S[:,0]); br=np.array([]); sc=[]; es=np.median(ee*np.sin(ww)); ds=n14(np.median(S[:,2]),min(np.median(S[:,3])*(1+es)/(1-es),1),np.median(ee),-np.median(ww),np.median(d[:,1]))
    for o_ in np.arange(om-4*os_,om+4*os_,.04):
        num=[]
        for q_ in build([ts,qlp],Tm,Pm,o_,ds*.5+.45,need=5):
            a=np.abs(q_[2]-q_[6]); i,j=a<ds*.36,a>ds*.55
            if i.sum()>=5 and min((j&(q_[2]<q_[6])).sum(),(j&(q_[2]>q_[6])).sum())>=4: c=np.polyfit(q_[2][j]-q_[6],q_[3][j],1); r_=np.std(q_[3][j]-np.polyval(c,q_[2][j]-q_[6])); num.append((q_[0],1-np.mean(q_[3][i]/np.polyval(c,q_[2][i]-q_[6])),r_*np.sqrt(1/i.sum()+1/j.sum())*2.5))
        if num: w_=np.array([1/a[2]**2 for a in num]); dd=np.array([a[1] for a in num]); sc.append((o_,(w_@dd)/w_.sum(),w_.sum()**-.5,num))
    sec=max(sc,key=lambda a:a[1]/a[2]) if sc else None; RR=R; prr,sgg=pri.copy(),sig.copy(); txt=f'secondary predicted at Tc+{om:.2f}+-{os_:.2f} d'
    if sec: txt+=f'; best dip at +{sec[0]:.2f} d: {sec[1]*1e6:.0f}+-{sec[2]*1e6:.0f} ppm in '+', '.join(f'S{a[0]} {a[1]*1e6:.0f}' for a in sec[3])
    if sec and sec[1]/sec[2]>6 and all(a[1]>.4*sec[1] for a in sec[3]):
        Rs=build([ts,qlp],Tm,Pm,sec[0],ds*.5+.45,need=5); RR=R+Rs; sgg[13]=0; w_=np.median(ww); ec=np.median(ee*np.cos(ww)); tgt=sec[0]/Pm
        gr=[(abs(((M_of(-np.pi/2-a,b)-M_of(np.pi/2-a,b))%(2*np.pi))/2/np.pi-tgt)*400+((b*np.sin(a)-es)/.02)**2*.02,a,b) for b in np.arange(.02,.8,.004) for a in np.arange(0,2*np.pi,.02)]; _,a,b=min(gr); p0=np.median(S,0); p0[5],p0[6],p0[13]=np.sqrt(b)*np.cos(a),np.sqrt(b)*np.sin(a),sec[1]; S,d,Rh,ac,bet,C,m=fit(RR,prr,sgg,p0,NS)
    out.append(rowf(S,d,'ref',len(R),len(RR)-len(R),Rh)); p0=np.median(S,0); lx=np.log(np.c_[S[:,7],S[:,8],1+S[:,13]]); X_=np.c_[np.ones(len(S)),S[:,7]/p0[7]-1,S[:,8]/p0[8]-1,S[:,9]-p0[9],S[:,3]-p0[3],S[:,13]-p0[13],S[:,4]/p0[4]-1]; cM=np.linalg.lstsq(X_,d[:,0]/np.median(d[:,0])-1,rcond=None)[0]; cR=np.linalg.lstsq(X_,S[:,2]*S[:,8]/np.median(S[:,2]*S[:,8])-1,rcond=None)[0]
    print(f'== TIC {tic} | Teff {teff:.0f}+-{eT:.0f} own R1 prior {r1:.3f}+-{eR:.3f} (FLAME {ap.radius_flame:.3f}, spec {sp.radius_flame_spec:.3f}, TIC {q["rad"]:.3f}) M1 prior {m1:.3f}+-{eM:.3f} | u {u[0]:.3f} {u[1]:.3f} | start e {e0:.2f} w {np.degrees(w0):.0f} K {K0:.1f} | primaries {[(r[0],r[1],round(r[5],3)) for r in R]}'); print('  ',txt); print('   rms ppm, beta:',[(round(a),round(b,2)) for a,b in bet],f'acc {ac:.2f}'); print('   error budget (dlnM2; dlnR2) from: M1 {:.1%};{:.1%}  R1 {:.1%};{:.1%}  u1 {:.1%};{:.1%}  b {:.1%};{:.1%}  L2 {:.1%};{:.1%}  K {:.1%};{:.1%}'.format(*[abs(c[i]*np.std(X_[:,i])) for i in range(1,7) for c in (cM,cR)]))
    np.savez(LOC+f'/fit_{tic}.npz',S=S[::16],d=d[::16],t=m[0],y=m[1],s=m[2],ev=m[3],mod=m[4],p=m[5],tv=tv,v=v,sv=sv,lab=np.array([f'S{r[0]}{"" if i<len(R) else " sec"}' for i,r in enumerate(RR)]))
    def again(nm,sets,pr,sg,rr=None,p=p0,C=C):
        if nm not in ONLY: return
        rr=rr if rr is not None else build(sets,Tm,Pm,0.,half)+(build(sets,Tm,Pm,sec[0],ds*.5+.45,need=5) if len(RR)>len(R) else [])
        if not rr: return
        S,d,Rh,*_=fit(rr,pr,sg,p.copy(),NS,C0=C); out.append(rowf(S,d,nm,sum(abs(r[6]-Tm-np.round((r[6]-Tm)/Pm)*Pm)<.2 for r in rr),0,Rh))
    fixld=sgg.copy(); fixld[9]=fixld[10]=1e-9; pl=prr.copy(); pl[9],pl[10]=.30,.22; pn=pl.copy(); sn=fixld.copy(); pn[7],pn[8],pn[13]=ap.mass_flame,ap.radius_flame,0; sn[7],sn[8],sn[13]=.07*ap.mass_flame,.05*ap.radius_flame,1e-9
    again('qlp',[qlp],prr,sgg); again('pdc',[pdc],prr,sgg); again('ldfix',[ts,qlp],pl,fixld,RR); again('note',[pdc,qlp],pn,sn,build([pdc,qlp],Tm,Pm,0.,half))
    o=pd.DataFrame(out); o.to_csv(LOC+f'/fit_{tic}.csv',index=False); print(o[['run','N_prim','N_sec','M2','M2_e','R2','R2_e','k','k_e','b','M1','R1','R1_e','P','K','e','w','l2','Rhat']].round(4).to_string(index=False),flush=True)
