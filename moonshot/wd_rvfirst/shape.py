"""Box-shape fit (duration, depth, T0, P) to QLP simple-aperture flux, uncertainties by resampling events."""
import numpy as np
t,F=np.load('.moonshot-local/qlpsap.npy'); i=np.argsort(t); t,F=t[i],F[i]; P0=10.28680; T00=2993.900
def prep(P,T0): n=np.round((t-T0)/P); return n,t-T0-n*P
n,x=prep(P0,T00); near=abs(x)<.45; t,F,n=t[near],F[near],n[near]
ids=[j for j in np.unique(n) if (abs(x[near][n==j])<.06).sum()>4 and (abs(x[near][n==j])>.12).sum()>10]
Ps=P0+np.arange(-8,9)*5e-5; Ts=T00+np.arange(-.05,.051,.01); Ds=np.arange(.04,.20,.01)
S=np.zeros((len(ids),len(Ps),len(Ts),len(Ds),3))  # chi2 terms per event: S0, Sd, Sdd for depth d, with free baseline
for a,j in enumerate(ids):
    m=n==j; T,f=t[m],1e6*(1-F[m]); sg=1.4826*np.median(abs(np.diff(f)))/2**.5; sg=np.hypot(sg,300); f=np.clip(f,-8*sg,8*sg)
    for b,P in enumerate(Ps):
        for c,T0 in enumerate(Ts):
            y=abs(T-T0-j*P)
            for d,D in enumerate(Ds):
                q=(y<D/2)*1.; q0=q-q.mean(); f0=f-f.mean(); S[a,b,c,d]=(f0@f0/sg**2,q0@f0/sg**2,q0@q0/sg**2)
def best(w):
    s=np.tensordot(w,S,1); g=np.where(s[...,1]>0,s[...,1]**2/np.maximum(s[...,2],1e-9),0); k=np.unravel_index(g.argmax(),g.shape); return Ps[k[0]],Ts[k[1]],Ds[k[2]]*24,s[k][1]/s[k][2],g.max()
N=len(ids); b=best(np.ones(N)); rng=np.random.default_rng(1); R=np.array([best(rng.multinomial(N,np.ones(N)/N).astype(float))[:4] for _ in range(300)])
print('events',N,'| best P %.5f T0 %.3f duration %.1f h depth %.0f ppm (diluted) dchi2 %.0f'%b); print('16/50/84%:',dict(zip(('P','T0','dur_h','depth'),np.percentile(R,[16,50,84],axis=0).T.round(5).tolist())))
