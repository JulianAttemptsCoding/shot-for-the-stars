"""Second stage: Keplerian eccentricity from epoch RVs + raw-flux dips at the listed epoch and half an orbit later (per-event quadratic baselines), all sectors."""
import io,glob,requests,numpy as np,pandas as pd,warnings,sys; warnings.filterwarnings('ignore')
from astropy.io import fits; from concurrent.futures import ThreadPoolExecutor
from scipy.optimize import least_squares
sys.path.insert(0,'toi_orbits')
o=pd.concat([pd.read_csv(f'toi_orbits/data/rescreen_{k}.csv',dtype={'gaia':str}) for k in ('TOI','CTOI')]); z=o[(o.phase_from_behind.abs()<.06+2*o.phase_err)&(o.phase_err<.08)&(o.m2>.28)&(o.m2<1.45)].copy()
E=pd.concat([pd.read_csv(f,dtype={'source_id':str},low_memory=False) for f in ('toi_orbits/data/epoch_rv.csv.gz','ctoi_rv/data/epoch_rv_ctoi.csv.gz')]); E=E[E.source_id.isin(z.gaia)&(E.rv_validity_flag.astype(str).str.lower()=='true')&(E.radial_velocity_error>0)&(E.rv_outlier_condition.fillna(0)==0)].drop_duplicates(['source_id','obs_time_rv'])
T=pd.concat([pd.read_csv('gaia_transits/data/toi.txt',sep='|',dtype=str).rename(columns={'TOI':'name','Epoch (BJD)':'T0','Duration (hours)':'dur'})[['name','T0','dur']],pd.read_csv('gaia_transits/data/ctoi.txt',sep='|',dtype=str).rename(columns={'CTOI':'name','Transit Epoch (BJD)':'T0','Duration (hrs)':'dur'})[['name','T0','dur']]]).drop_duplicates('name').set_index('name')
def kep(g,P):
    t=g.obs_time_rv.values+2455197.5; v=g.radial_velocity.values; s=g.radial_velocity_error.values; t0=t.mean()
    def m(p):
        k,h,l,lam,c,dP=p; e=min(np.hypot(h,l),.95); w=np.arctan2(l,h); M=2*np.pi*(t-t0)/(P+dP)+lam-w; Ea=M+e*np.sin(M)
        for _ in range(40): Ea=Ea-(Ea-e*np.sin(Ea)-M)/(1-e*np.cos(Ea))
        f=2*np.arctan2(np.sqrt(1+e)*np.sin(Ea/2),np.sqrt(1-e)*np.cos(Ea/2)); return (v-c-k*(np.cos(f+w)+e*np.cos(w)))/s
    B=None
    for lam in np.arange(0,6.28,.8):
        for h,l in ((.02,0),(-.2,.1),(.2,-.1)):
            try: q=least_squares(m,[max(np.std(v)*1.4,5),h,l,lam,v.mean(),0],bounds=([0,-.9,-.9,-10,-900,-.003*P],[400,.9,.9,10,900,.003*P]),x_scale=[10,.1,.1,1,10,1e-3*P])
            except Exception: continue
            if B is None or q.cost<B.cost: B=q
    J=np.linalg.pinv(B.jac.T@B.jac)*max(1,2*B.cost/(len(t)-6)); return np.hypot(B.x[1],B.x[2]),np.sqrt(max(J[1,1],J[2,2])),2*B.cost/(len(t)-6)
def one(r):
    e,ee,x2=kep(E[E.source_id==r.gaia],r.P); a=dict(name=r.name_,disp=r.disp,P=r.P,m2=r.m2,M1=r.M1,ph=r.phase_from_behind,e=e,ee=ee,listed=r.depth); T0=float(T.loc[r.name_,'T0'])-2457000; w=float(T.loc[r.name_,'dur']) if pd.notna(T.loc[r.name_,'dur']) else 3.; w=min(max(w,.5),.08*r.P*24)/24
    q=f'{int(r.tic):016d}'; p=f'{q[:4]}/{q[4:8]}/{q[8:12]}/{q[12:]}'; L=[]
    def g(s):
        try:
            c=requests.get(f'https://archive.stsci.edu/hlsps/qlp/s{s:04d}/{p}/hlsp_qlp_tess_ffi_s{s:04d}-{q}_tess_v01_llc.fits',timeout=30)
            if c.status_code!=200: return
            d=fits.open(io.BytesIO(c.content))[1].data; f=np.array(d['SAP_FLUX'],float); t=np.array(d['TIME'],float); k=np.isfinite(t*f)&(d['QUALITY']==0)&(f>0); return t[k],f[k]/np.median(f[k])
        except Exception: return
    with ThreadPoolExecutor(8) as ex: L=[y for y in ex.map(g,range(1,100)) if y]
    if not L: return a
    Pl=r.listedP*r.mult; t=np.concatenate([y[0] for y in L]); f=np.concatenate([y[1] for y in L]); BB=(-1,)
    span=np.abs(t-T0).max()/Pl
    for P in Pl+np.arange(-1,1.0001,min(1,.25*w/span/(.0008*Pl)))*.0008*Pl:   # sharpen the listed period
        x=(t-T0+P/2)%P-P/2; i=abs(x)<w*.4; b=(abs(x)>.65*w)&(abs(x)<2*w); d=(np.median(f[b])-f[i].mean())*i.sum()**.5 if i.sum()>5 and b.sum()>5 else -1
        if d>BB[0]: BB=(d,P)
    P=BB[1] if len(BB)>1 else Pl
    for lab,c in (('dip',0),('half',.5)):
        D=[]; n=np.round((t-T0)/P-c); x=t-T0-(n+c)*P
        for j in np.unique(n[abs(x)<w]):
            b=(n==j)&(abs(x)>.65*w)&(abs(x)<2.6*w); i=(n==j)&(abs(x)<.4*w)
            if i.sum()<2 or (b&(x<0)).sum()<3 or (b&(x>0)).sum()<3: continue
            D.append(1e6*(1-(f[i]/np.polyval(np.polyfit(x[b],f[b],2),x[i])).mean()))
        D=np.array(D); a[lab+'_n']=len(D); a[lab]=np.median(D) if len(D) else np.nan; a[lab+'_e']=D.std(ddof=1)/len(D)**.5 if len(D)>1 else np.nan
    a['Pfit']=P; return a
z['name_']=z['name'].astype(str); R=[]
R=[one(r) for r in z.itertuples(index=False)][:0] if False else None
from concurrent.futures import ThreadPoolExecutor as TP
with TP(3) as ex: R=list(ex.map(one,list(z.drop(columns='name').itertuples(index=False))))
d=pd.DataFrame(R); d.to_csv('toi_orbits/data/rescreen_vet.csv',index=False); pd.set_option('display.width',230); print(len(d)); c=['name','disp','P','M1','m2','ph','e','ee','listed','dip_n','dip','dip_e','half_n','half','half_e']; print(d.sort_values('e')[c].round(3).to_string(index=False))
