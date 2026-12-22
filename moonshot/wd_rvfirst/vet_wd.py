"""Full vet of one occulted-WD candidate. usage: vet_wd.py targets.csv lc_dir sid P T0(BTJD) Tmag nuv|nan fuv|nan
Native-cadence events at 4 phases, box shape, half-split, difference-image centroid, DA temperature vs GALEX, companion mass."""
import sys,io,zipfile,requests,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore')
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits; from astropy.wcs import WCS
S=int(sys.argv[3]); P,T0,Tm=map(float,sys.argv[4:7]); nuv,fuv=map(float,sys.argv[7:9]); r=pd.read_csv(sys.argv[1]).set_index('source_id').loc[S]; out=[]
t,F=np.load(f'{sys.argv[2]}/{S}.npy'); k=np.isfinite(F)&(F<1.02)&(F>.9); t,F=t[k],F[k]
M1,R1=r.mass_flame,r.radius_flame; a=215.03*((M1+r.m2min)*(P/365.25)**2)**(1/3); Tc=P/np.pi*R1/a
def ev(p,t0,w,c=0,m=None):
    T,f=(t,F) if m is None else (t[m],F[m]); n=np.round((T-t0)/p-c); x=T-t0-(n+c)*p; O=[]
    for j in np.unique(n[abs(x)<2.5*w]):
        q=(n==j)&(abs(x)<w/2); b=(n==j)&(abs(x)>.7*w)&(abs(x)<2.5*w)
        if q.sum()>=2 and (x[b]<0).sum()>=2 and (x[b]>0).sum()>=2: O.append(1e6*(np.median(F[b] if m is None else f[b])-(f[q].mean())))
    return np.array(O)
def st(y): return 'n %d mean %.0f +- %.0f median %.0f'%(len(y),y.mean(),y.std(ddof=1)/len(y)**.5,np.median(y)) if len(y)>2 else f'n {len(y)}'
B=(-1,)
for p in P+np.linspace(-1,1,21)*Tc/(np.ptp(t)/P)/2:
    for t0 in T0+np.linspace(-.8,.8,33)*Tc:
        for w in Tc*np.array([.4,.55,.7,.85,1.,1.15,1.35]):
            x=abs((t-t0+p/2)%p-p/2); q=x<w/2; b=(x>.7*w)&(x<2.5*Tc)
            if q.sum()>6:
                d=F[b].mean()-F[q].mean(); z=d*q.sum()**.5
                if z>B[0]: B=(z,p,t0,w)
_,p,t0,w=B; print(f'== {S} P {p:.6f} T0 {t0:.4f} duration {w*24:.2f} h (full chord for b=0 {Tc*24:.2f} h) baseline {np.ptp(t):.0f} d'); D=ev(p,t0,w)
print('dip:',st(D),'|',' '.join(f'ph{c}: {st(ev(p,t0,w,c))}' for c in (.5,.25,.75))); g=np.arange(.05,.951,.01); s=[ev(p,t0,w,c) for c in g]; s=np.array([np.mean(y) if len(y)>2 else np.nan for y in s]); print('off-phase scan of mean event depth: std %.0f max %.0f at %.2f'%(np.nanstd(s),np.nanmax(s),g[np.nanargmax(s)]))
h=np.median(t); print('first half:',st(ev(p,t0,w,0,t<h)),'| second half:',st(ev(p,t0,w,0,t>=h)))
x=((t-t0+p/2)%p-p/2)*24; e=np.arange(-2.2,2.21,.25)*w*24; print('profile (h: ppm)',[(round((e[i]+e[i+1])/2,2),int(1e6*(np.median(F[(abs(x)>w*17)&(abs(x)<w*60)])-F[(x>=e[i])&(x<e[i+1])].mean()))) for i in range(len(e)-1) if ((x>=e[i])&(x<e[i+1])).sum()>3])
secs=requests.get(f'https://mast.stsci.edu/tesscut/api/v0.1/sector?ra={r.ra}&dec={r.dec}',timeout=60).json()['results']; sl=[int(q['sector']) for q in secs][-6:]
def im(sec):
    try:
        z=zipfile.ZipFile(io.BytesIO(requests.get(f'https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={r.ra}&dec={r.dec}&x=11&y=11&units=px&sector={sec}',timeout=100).content)); H=fits.open(io.BytesIO(z.read(z.namelist()[0]))); d=H[1].data; T,f=d['TIME'],d['FLUX'].astype(float); o=np.isfinite(T)&(d['QUALITY']==0)&np.isfinite(f[:,5,5]); T,f=T[o],f[o]; f=f-np.nanpercentile(f.reshape(len(f),-1),10,axis=1)[:,None,None]
        n=np.round((T-t0)/p); X=T-t0-n*p; O=[]
        for j in np.unique(n):
            q=(n==j)&(abs(X)<.42*w); c1=(n==j)&(X<-.7*w)&(X>-2.3*w); c2=(n==j)&(X>.7*w)&(X<2.3*w)
            if min(q.sum(),c1.sum(),c2.sum())>1: O.append((f[c1].mean(0)+f[c2].mean(0))/2-f[q].mean(0))
        if len(O)<2: return f'S{sec}: {len(O)} events'
        O=np.array(O); D=O.mean(0); M=np.nanmedian(f,0); tx,ty=WCS(H[2].header).all_world2pix([[r.ra,r.dec]],0)[0]; yy,xx=np.mgrid[:11,:11]; ap=(xx-tx)**2+(yy-ty)**2<2.6**2; c=lambda I:((np.clip(I,0,None)*ap*xx).sum()/(np.clip(I,0,None)*ap).sum(),(np.clip(I,0,None)*ap*yy).sum()/(np.clip(I,0,None)*ap).sum()); core=(xx-tx)**2+(yy-ty)**2<1.5**2; pe=1e6*O[:,core].sum(1)/M[core].sum(); cd=c(D)
        return f'S{sec}: {len(O)} ev, core depth {pe.mean():.0f} +- {pe.std(ddof=1)/len(pe)**.5:.0f} ppm, diff-centroid minus target ({(cd[0]-tx)*21:+.0f}",{(cd[1]-ty)*21:+.0f}"), direct ({(c(M)[0]-tx)*21:+.0f}",{(c(M)[1]-ty)*21:+.0f}")'
    except Exception as E: return f'S{sec}: {type(E).__name__} {str(E)[:50]}'
with ThreadPoolExecutor(3) as ex: print('\n'.join(ex.map(im,sl)))
X={}
for l in open('.moonshot-local/berg/M0.60').read().splitlines()[2:]:
    q=l.split()
    if len(q)<44 or q[0]=='Teff':
        if X: break
        continue
    q=list(map(float,q))
    if q[0] in X: break
    X[q[0]]=(q[8],q[41],q[42])
T=np.array(sorted(X)); X=np.array([X[i] for i in T]); mu=5*np.log10(100/r.parallax); lo,mid,hi=[Tm-mu-2.5*np.log10(q*1e-6) for q in (max(D.mean()*.8,1),D.mean(),D.mean()*1.2)]; Q=[np.interp(-m,-X[:,0],T) for m in (lo,mid,hi)]
print('T_WD from depth (0.60 Msun DA, +-20%% depth): %.0f [%.0f, %.0f] K -> predicted FUV %.1f [%.1f, %.1f], NUV %.1f [%.1f, %.1f] | GALEX FUV %s NUV %s'%(Q[1],Q[0],Q[2],*[np.interp(z,T,X[:,j])+mu for j in (1,2) for z in (Q[1],Q[2],Q[0])],fuv,nuv)); print('M2 (edge-on) %.2f for M1 %.2f'%(r.m2min,M1))
