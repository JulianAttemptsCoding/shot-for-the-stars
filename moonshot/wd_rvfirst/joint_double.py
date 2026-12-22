"""CTOI 290048573: joint fit of both eclipses (raw TESS flux, per-event quadratic baselines) + K1, including self-lensing, limb darkening and exposure smearing.
Free: M1,R1,R2,b,K1,F2/F1,T0. Priors: M1 .38+-.03, R1 .36+-.025 (Gaia/M-dwarf relation level), K1 115.0+-2.6. Errors inflated to match the observed event-to-event scatter.
env BL = half-length of the local baseline in hours (default 1.95).
usage: joint_double.py SPOC|QLP [inject R2 in Rsun]"""
import sys,io,os,requests,numpy as np,warnings; warnings.filterwarnings('ignore')
from astropy.io import fits; from concurrent.futures import ThreadPoolExecutor
kind=sys.argv[1]; INJ=float(sys.argv[2]) if len(sys.argv)>2 else None; P,T00,tic,W=1.483388,938.0130,290048573,.53/24; BL=float(os.environ.get('BL','1.95'))/24; z=f'{tic:016d}'; p=f'{z[:4]}/{z[4:8]}/{z[8:12]}/{z[12:]}'
def get(s):
    u=f'https://archive.stsci.edu/hlsps/tess-spoc/s{s:04d}/target/{p}/hlsp_tess-spoc_tess_phot_{z}-s{s:04d}_tess_v1_lc.fits' if kind=='SPOC' else f'https://archive.stsci.edu/hlsps/qlp/s{s:04d}/{p}/hlsp_qlp_tess_ffi_s{s:04d}-{z}_tess_v01_llc.fits'
    try:
        q=requests.get(u,timeout=60)
        if q.status_code!=200: return
        d=fits.open(io.BytesIO(q.content))[1].data; f=np.array(d['PDCSAP_FLUX' if kind=='SPOC' else 'SAP_FLUX'],float); t=np.array(d['TIME'],float); o=np.isfinite(t*f)&(d['QUALITY']==0)&(f>0); return s,t[o],f[o]/np.median(f[o])
    except Exception: return
import pickle; cf=f'.moonshot-local/jd_{kind}.pkl'
if os.path.exists(cf): R=pickle.load(open(cf,'rb'))
else:
    with ThreadPoolExecutor(6) as ex: R=[r for r in ex.map(get,[1,27,28,67,68,94,95]+list(range(101,107))) if r]
    pickle.dump(R,open(cf,'wb'))
print(kind,'sectors',[(r[0],len(r[1])) for r in R])
RS=215.03; GMC=2.1227e-6   # Rsun per AU; GM/c^2 in Rsun
def phys(q):
    M1,R1,R2,b,K,F,dT=q; f=1.0361e-7*K**3*P; M2=.6; 
    for _ in range(3):
        a=RS*((M1+M2)*(P/365.25)**2)**(1/3); s3=max(1-(b*R1/a)**2,1e-3)**1.5
        for _ in range(12): M2=(f*(M1+M2)**2/s3)**(1/3)
    return M2,a
SUB=np.linspace(-.5,.5,7)
def model(q,x,c,texp):       # x: days from the event centre (c=0: WD behind; .5: WD in front)
    M1,R1,R2,b,K,F,dT=q; M2,a=phys(q); u=x[:,None]+texp[:,None]*SUB[None]-dT; d=np.hypot(a*np.sin(2*np.pi*u/P),b*R1); g=np.clip((R1+R2-d)/(2*R2),0,1)
    if c==0: return 1-F/(1+F)*g.mean(1)
    mu=np.sqrt(np.clip(1-(d/R1)**2,0,1)); I=(1-.25*(1-mu)-.35*(1-mu)**2)/(1-.25/3-.35/6); re2=4*M2*GMC*a; return 1-((R2**2-2*re2)/R1**2*I*g/(1+F)).mean(1)
D={0:[],.5:[]}; ndep={0:[],.5:[]}
for s,t,f in R:
    te=np.median(np.diff(t))
    for c in (0,.5):
        n=np.round((t-T00)/P-c); x=t-T00-(n+c)*P
        for j in np.unique(n[abs(x)<.3*W]):
            m=(n==j)&(abs(x)<BL); X,Y=x[m],f[m].copy(); b=abs(X)>.6*W+te/2
            if (b&(X<0)).sum()<3 or (b&(X>0)).sum()<3: continue
            if INJ and c==.5: Y*=model([.38,.34,INJ,0,115.,.0045,0],X,.5,np.full(len(X),te))
            pf=np.polyfit(X[b],Y[b],2); Y=Y/np.polyval(pf,X); sg=max(1.48*np.median(abs(Y[b]-1)),1e-4)*np.sqrt(b.sum()/(b.sum()-3)); D[c].append((X,Y,np.full(len(X),te),sg)); i=abs(X)<.42*W
            if i.sum()>1: ndep[c].append((1e6*(1-Y[i].mean()),1e6*sg/i.sum()**.5))
infl={}
for c in D:
    v=np.array(ndep[c]); infl[c]=max(1,v[:,0].std(ddof=1)/np.sqrt((v[:,1]**2).mean())); print('phase',c,'events',len(D[c]),'mean depth %.0f +- %.0f ppm'%(v[:,0].mean(),v[:,0].std(ddof=1)/len(v)**.5),'error inflation %.2f'%infl[c])
A={c:tuple(np.concatenate([d[k] for d in D[c]]) for k in range(3))+(np.concatenate([np.full(len(d[0]),d[3]*infl[c]) for d in D[c]]),) for c in D}
def lp(q,lens=1):
    M1,R1,R2,b,K,F,dT=q
    if not(.2<M1<.6 and .2<R1<.6 and 1e-4<R2<.05 and 0<=b<1 and 0<F<.05 and abs(dT)<.01): return -np.inf
    l=-.5*(((M1-.38)/.03)**2+((R1-.36)/.025)**2+((K-115)/2.6)**2)+np.log(R2)*0
    for c in A: x,y,te,s=A[c]; r=np.clip((y-model(q,x,c,te))/s,-4,4); l-=.5*(r**2).sum()
    return l
def chain(seed,N=5000):
    g=np.random.default_rng(seed); q=np.array([.38,.35,.013,.3,115,.0048,0]); s=np.array([.02,.015,.002,.15,2,.0003,.0004])*.5; L=lp(q); C=[]; acc=0; S=np.diag(s**2)
    for i in range(N):
        if i in (1000,2000): S=np.cov(np.array(C[i//2:]).T)*2.38**2/7+np.diag((s*1e-3)**2)
        w=g.multivariate_normal(q,S); l=lp(w)
        if np.log(g.random())<l-L: q,L=w,l; acc+=1
        C.append(q)
    return np.array(C[2000:]),acc/N
if __name__=='__main__':
    from concurrent.futures import ThreadPoolExecutor as TP
    out=[chain(k) for k in range(2)]; Z=np.stack([o[0] for o in out]); m=Z.mean(1); v=Z.var(1).mean(0); rh=np.sqrt(1+m.var(0,ddof=1)/v); print('acceptance',[round(o[1],2) for o in out],'Rhat',rh.round(3)); Y=Z.reshape(-1,7); M2=np.array([phys(q)[0] for q in Y[::5]]); f=lambda a:'%.4g (%.4g-%.4g)'%tuple(np.percentile(a,[50,16,84]))
    for i,n in enumerate(['M1','R1','R2','b','K1','F2/F1','dT']): print(' ',n,f(Y[:,i]))
    print('  M2',f(M2),'  R2 95%%: %.4f-%.4f'%tuple(np.percentile(Y[:,2],[2.5,97.5])),'frac R2>.02 %.3f'%(Y[:,2]>.02).mean())
