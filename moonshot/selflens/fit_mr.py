"""Mass and radius of the companion in an SB1 + front-eclipse system. Free: R2/R1, b, T0 (epoch), P (TESS), M1, R1, K, e, w with Gaia priors (FLAME M1 and R1: 7% and 5%, Gaussian). Dark companion. 10-min bins (30-min in sectors 1-26), supersampled to the true exposure.
usage (venv): fit_mr.py source_id [inject k b]  -> .moonshot-local/mr/<id>[_inj].json"""
import sys,json,re,numpy as np,pandas as pd,batman,emcee,warnings; warnings.filterwarnings('ignore')
g=int(sys.argv[1]); inj=[float(x) for x in sys.argv[3:5]] if len(sys.argv)>3 else None; r=pd.read_csv(__import__('os').environ.get('TF','moonshot/selflens/targets_front.csv')).set_index('source_id').loc[g]; z=np.load(__import__('os').environ.get('CA','.moonshot-local/sl_fall')+f'/{g}.npz'); rng=np.random.default_rng(1)
s=open(__import__('os').environ.get('AS','.moonshot-local/as')+f'/{g}.txt',encoding='utf-8',errors='ignore').read(); W=max(r.T14_h/24*.85,.12); T=z['t']; F=z['f']; S=z['sec']
ev=[]; tol=max(3.5*r.sT,.7)
for sec,t,d,q,pf in re.findall(r'S(\d+) t ([\d.]+) depth (\d+) ppm z (\d+) .*?from front ([-+][\d.]+) d',s):
    if abs(float(pf))<tol and int(sec) in S and not any(abs(float(t)-e[1])<.4 for e in ev): ev.append((int(sec),float(t),float(d)))
md=max(e[2] for e in ev); ev=[e for e in ev if e[2]>.6*md]; H=1.6*W+.15
G=6.674e-11; Ms=1.989e30; Rs=6.957e8
def m2of(K,P,e,M1,si):
    f=(K*1e3)**3*P*86400*(1-e*e)**1.5/(2*np.pi*G)/Ms; m=.3
    for _ in range(40): m=(f*(M1+m)**2)**(1/3)/si
    return m
ev=[e for e in ev if ((S==e[0])&(abs(T-e[1])<.4*W)).sum()>2 and ((S==e[0])&(abs(T-e[1])<H)&(abs(T-e[1])>.75*W)).sum()>8]
ev=ev[::max(1,-(-len(ev)//int(__import__('os').environ.get('NE','99'))))]   # NE caps the number of events, spread over the full time span
n0=np.array([round((e[1]-ev[0][1])/r.period) for e in ev]); D=[]
for e in ev:
    k=(S==e[0])&(abs(T-e[1])<H); D.append((T[k],F[k]/np.median(F[k])))
teff_u=(.30,.22)
def xt(t): return max(10.,float(np.median(np.diff(t)))*1440)/1440.   # 30-min exposures in sectors 1-26
def model(p,t):
    k,b,t0,P,M1,R1,K,ec,w=p; cosfac=(1-ec*ec)/(1+ec*np.sin(w)); m2=m2of(K,P,ec,M1,1.); a=(G*(M1+m2)*Ms*(P*86400)**2/(4*np.pi**2))**(1/3)/Rs/R1; ci=b/(a*cosfac)
    if ci>=.2: return None
    q=batman.TransitParams(); q.t0=t0; q.per=P; q.rp=k; q.a=a; q.inc=np.degrees(np.arccos(ci)); q.ecc=ec; q.w=np.degrees(w); q.u=list(teff_u); q.limb_dark='quadratic'
    return batman.TransitModel(q,t,supersample_factor=9 if xt(t)>.015 else 5,exp_time=xt(t)).light_curve(q)
P0=r.period
if len(set(n0))>1: P0=np.polyfit(n0,[e[1] for e in ev],1)[0]
c0=np.array([np.sqrt(md*1e-6),.3,ev[0][1],P0,r.mass_flame,r.radius_flame,r.semi_amplitude_primary,r.eccentricity,np.radians(r.arg_periastron)])
sd=np.array([0,0,0,0,.07*r.mass_flame,.05*r.radius_flame,r.semi_amplitude_primary_error,max(r.eccentricity_error,.003),np.radians(max(r.arg_periastron_error,.3))])
def resid(p,t,f,sig):
    m=model(p,t)
    if m is None: return None
    A=np.c_[m,m*(t-t.mean()),m*(t-t.mean())**2]; c,*_=np.linalg.lstsq(A,f,rcond=None); return (f-A@c)/sig
SG=[]
for (t,f),e in zip(D,ev):
    o=abs(t-e[1])>.75*W; c=np.polyfit(t[o]-e[1],f[o],2); x=f[o]-np.polyval(c,t[o]-e[1]); w1=1.4826*np.median(abs(x)); nb=len(x)//6; h=x[:nb*6].reshape(-1,6).mean(1).std()*np.sqrt(6) if nb>2 else w1; SG.append(max(w1,h))
if inj:
    p=c0.copy(); p[0],p[1]=inj; D2=[]
    for i,((t,f),e) in enumerate(zip(D,ev)): D2.append((t,model(p,t)*(1+rng.normal(0,SG[i],len(t)))))
    D=D2
def lnp(p):
    k,b=p[0],p[1]
    if not(.02<k<1.2 and 0<=b<1+k and 0<=p[7]<.95 and p[4]>.2 and p[5]>.2 and p[6]>0 and abs(p[2]-c0[2])<.4 and abs(p[3]-c0[3])<.05): return -np.inf
    l=-.5*(((p[4:]-c0[4:])/sd[4:])**2).sum()
    for (t,f),sig in zip(D,SG):
        x=resid(p,t,f,sig)
        if x is None: return -np.inf
        l-=.5*(x*x).sum()
    return l if np.isfinite(l) else -np.inf
nw=28; S0=np.array([.05*c0[0],.2,.01,.0005]+list(sd[4:]*.5)); best=[]
for b in (.1,.5,.8,c0[0]+.7): q=c0.copy(); q[1]=b; q[0]=c0[0]*(1 if b<.9 else 1.6); best.append((lnp(q),b,q[0]))
x0=[]
while len(x0)<nw:
    b=rng.uniform(0,.95); q=c0+S0*rng.normal(size=9); q[1]=b; q[0]=c0[0]*rng.uniform(.95,1.2)
    if np.isfinite(lnp(q)): x0.append(q)
E=emcee.EnsembleSampler(nw,9,lnp,moves=[(emcee.moves.DEMove(),.8),(emcee.moves.DESnookerMove(),.2)]); N=int(sys.argv[2]) if len(sys.argv)>2 and not inj else 2500; E.run_mcmc(np.array(x0),N); C=E.get_chain(discard=N//2,flat=True); LP=E.get_log_prob(discard=N//2,flat=True)
hh=E.get_chain(discard=N//2); gr=float(np.max([np.sqrt(((h:=hh[:,:,j]).mean(0).var(ddof=1)*len(h)+h.var(0).mean())/h.var(0).mean()/1) if 0 else abs(hh[:len(hh)//2,:,j].mean()-hh[len(hh)//2:,:,j].mean())/hh[:,:,j].std() for j in range(9)]))
m2=np.array([m2of(c[6],c[3],c[7],c[4],1.) for c in C[::7]]); c=C[::7]; R2=c[:,0]*c[:,5]; bp=C[LP.argmax()]; chi=sum((resid(bp,t,f,sg)**2).sum() for (t,f),sg in zip(D,SG)); npt=sum(len(t) for t,_ in D); q=lambda x:[round(float(v),4) for v in np.percentile(x,[16,50,84])]
rho=c[:,4]/c[:,5]**3; o=dict(source_id=g,inject=inj,n_events=len(ev),chi2=round(float(chi),1),npt=npt,k=q(c[:,0]),b=q(c[:,1]),M2=q(m2),R2=q(R2),M1=q(c[:,4]),R1=q(c[:,5]),P=q(c[:,3]),grazing=round(float((c[:,1]>1-c[:,0]).mean()),3),R1_pull=round(float((np.median(c[:,5])-c0[5])/sd[5]),2),M1_pull=round(float((np.median(c[:,4])-c0[4])/sd[4]),2),e_pull=round(float((np.median(c[:,7])-c0[7])/sd[7]),2),drift=round(gr,2),acc=round(float(E.acceptance_fraction.mean()),2))
json.dump(o,open(__import__('os').environ.get('OUT','.moonshot-local/mr')+f'/{g}{"_inj" if inj else ""}.json','w')); print(json.dumps(o))
