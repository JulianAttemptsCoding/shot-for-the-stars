"""Pulse search at Gaia-predicted companion-in-front times. A(t) = mean(core) - local quadratic fitted to side bands 0.6-2.2 T14; stretches with side-band rms > 2.5x the star median are dropped blind; sigma per sector = MAD of A over that sector (includes red noise).
Z(shift,dP) = inverse-variance stack over predicted events; the maximum within +-3 sT and +-3 sigma_P is kept. Null: each event moved to a random time in the same sector, 40 draws.
usage: search.py cache out [k]  -> k injects k x the predicted net pulse at a time drawn from the Gaia timing error"""
import sys,os,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore')
from concurrent.futures import ProcessPoolExecutor
CTRL=[4763604543604790272,5213080743808714112]; C,OUT=sys.argv[1],sys.argv[2]; INJ=float(sys.argv[3]) if len(sys.argv)>3 else 0
BACK=os.environ.get('MODE')=='BACK'   # BACK: look for DIPS at companion-behind (flux inverted); INJ is then a dip depth in ppm
T=pd.read_csv('moonshot/selflens/targets_back.csv' if BACK else 'moonshot/selflens/targets.csv').set_index('source_id')
if BACK: T['Tfront']=T.Tback; T['net_ppm']=1.; STEP=1/144; from scipy.signal import fftconvolve
def one(g):
    z=np.load(f'{C}/{g}.npz'); t,f,sec=z['t'],z['f'].copy(),z['sec']; r=T.loc[g]
    if len(t)<200: return
    if BACK: f=2-f
    P,T0,sT,W=r.period,r.Tfront,min(max(r.sT,.08),1.5),max(r.T14_h/24*.85,.12); rng=np.random.default_rng(g%2**32)
    if INJ: ds=rng.normal(0,sT); x=(t-T0-ds+P/2)%P-P/2; f=f+INJ*r.net_ppm*1e-6*(abs(x)<W/2)
    G,A,S=[],[],[]; RM,a_all=[],[]
    for s in np.unique(sec):
        m=sec==s; b0=np.floor(t[m]*144).astype(int); n=b0.max()-b0.min()+1; y=np.zeros(n); w=np.zeros(n); y[b0-b0.min()]=f[m]-1; w[b0-b0.min()]=1; g0=(b0.min()+.5)/144
        md0=np.median(f[m])-1; spk=abs(y-md0)>.15; y[spk]=0; w[spk]=0
        h=int(np.ceil(2.2*W*144)); u=np.arange(-h,h+1)/(W*144); core=(abs(u)<=.42)*1.; side=(abs(u)>=.6)*1.
        if n<3*h: continue
        cv=lambda arr,ker: fftconvolve(arr,ker[::-1],mode='same')
        M=[cv(w,side*u**k) for k in range(5)]; B=[cv(w*y,side*u**k) for k in range(3)]; yy=cv(w*y*y,side); C0=[cv(w,core*u**k) for k in range(3)]; Cy=cv(w*y,core)
        good=(C0[0]>.5*core.sum())&(cv(w,side*(u<0))>.4*side.sum()/2)&(cv(w,side*(u>0))>.4*side.sum()/2)
        MM=np.array([[M[i+j] for j in range(3)] for i in range(3)]).transpose(2,0,1); BB=np.array(B).T; sol=np.zeros((n,3)); sol[good]=np.linalg.solve(MM[good]+1e-9*np.eye(3),BB[good][:,:,None])[:,:,0]
        a=np.where(good,(Cy-sum(sol[:,k]*C0[k] for k in range(3)))/np.maximum(C0[0],1),np.nan); rms=np.sqrt(np.maximum(yy-(sol*BB).sum(1),0)/np.maximum(M[0]-3,1)); g_=g0+np.arange(n)/144; a[~good]=np.nan; RM.append(rms[good]); a_all.append((a,rms,g_))
    if not a_all: return
    mr=np.median(np.concatenate(RM)) if sum(map(len,RM)) else 1
    for a,rms,g_ in a_all:
        a=a.copy(); a[rms>2.5*mr]=np.nan
        k=np.isfinite(a)
        if k.sum()<20: continue
        md=np.median(a[k]); sg=1.4826*np.median(abs(a[k]-md)); G.append(g_); A.append(np.clip((a-md)/sg,-12,12)); S.append(sg)
    if not G: return
    sh=np.arange(-3*sT,3*sT+.01,1/24); nmid=np.median(np.concatenate(G)); n0=round((nmid-T0)/P); dPs=np.linspace(-3,3,13)*r.period_error if r.period_error*len(G)>.02 else np.array([0.]); E=[]
    for i,gg in enumerate(G):
        for n in range(int(np.ceil((gg[0]-3*sT-T0)/P)),int(np.floor((gg[-1]+3*sT-T0)/P))+1): E.append((i,n))
    if not E: return
    def stack(offs):
        num=np.zeros((len(dPs),len(sh))); den=num.copy(); cnt=num.copy(); each=[]
        for (i,n),o in zip(E,offs):
            tc=T0+n*P+(n-n0)*dPs[:,None]+sh[None]+o; k=np.round((tc-G[i][0])/STEP).astype(int); ok=(k>=0)&(k<len(G[i])); a=np.where(ok,A[i][np.clip(k,0,len(G[i])-1)],np.nan); ok=np.isfinite(a); a=np.where(ok,a,0); w=1/S[i]; num+=a*w; den+=ok*w*w; cnt+=ok; each.append((a,ok))
        return np.where(cnt>0,num/np.sqrt(np.maximum(den,1e-30)),0),den,cnt,each,num
    Z,den,cnt,each,num=stack([0]*len(E)); i,j=np.unravel_index(Z.argmax(),Z.shape); mn=Z.min()
    N=[]
    for _ in range(40):
        of=[]
        for (q,n) in E: gg=G[q]; of.append(rng.uniform(gg[0],gg[-1])-(T0+n*P))
        z_=stack(of)[0]; N.append((z_.max(),-z_.min()))
    N=np.array(N); zs=[(float(round(a[i,j],1)),int(round(1e6*a[i,j]*S[e[0]]))) for (a,ok),e in zip(each,E) if ok[i,j]]; v=sorted([x[0] for x in zs]); 
    return dict(source_id=g,G=r.phot_g_mean_mag,P=P,m2=r.m2min,pred=r.net_ppm,ptr=r.ptr,sT=sT,nev=int(cnt[i,j]),Z=Z[i,j],ppm=1e6*num[i,j]/den[i,j],shift=sh[j],dP=dPs[i]/max(r.period_error,1e-9),nullmax=N[:,0].max(),nullmed=np.median(N[:,0]),Zdip=-mn,nullZ=N[0,0],second=v[-2] if len(v)>1 else np.nan,events=str(zs[:8]))
if __name__=='__main__':
    I=[int(f[:-4]) for f in os.listdir(C) if f.endswith('.npz')]
    if INJ: I=I[::3]
    with ProcessPoolExecutor(4) as ex: d=pd.DataFrame([x for x in ex.map(one,I,chunksize=16) if x]); d.to_csv(OUT,index=False)
    d['ok']=(d.Z>5)&(d.Z>d.nullmax)&(d.nev>1)&(d.second>2)&(BACK|((d.ppm<4*d.pred)&(d.ppm>.25*d.pred))); print('searched',len(d),'events>=2:',(d.nev>1).sum(),'| Z>5: pulses',(d.Z>5).sum(),'dips',(d.Zdip>5).sum(),'null draw',(d.nullZ>5).sum(),'| passing all cuts',d.ok.sum())
    if INJ: q=d[d.nev>1]; print('recovered of nev>=2: %.2f'%q.ok.mean(),'| by predicted ppm:',{f'{lo}-{hi}':(round(q.ok[q.pred.between(lo,hi)].mean(),2),int(q.pred.between(lo,hi).sum())) for lo,hi in ((150,300),(300,600),(600,1200),(1200,9000))},'| fails: Z>5 %.2f, >nullmax %.2f, second>2 %.2f'%((q.Z>5).mean(),(q.Z>q.nullmax).mean(),(q.second>2).mean()))
    else: pd.set_option('display.width',250,'display.max_colwidth',90); print(d[d.source_id.isin(CTRL)].round(2).T.to_string()); print(d[d.ok].sort_values('Z',ascending=False).head(25)[['source_id','G','P','m2','pred','sT','nev','Z','nullmax','ppm','shift','second','Zdip','events']].round(2).to_string(index=False))
