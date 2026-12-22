"""UV-bright dark-companion binaries: dip test at the conjunction fixed by each star's own Gaia epoch RVs.
Predicted depth: M_FUV -> DA 0.60 Msun model I-band flux / host. Window scans +-3 sigma of the propagated ephemeris; same scan at 24 other phases = null."""
import os,numpy as np,pandas as pd
from concurrent.futures import ProcessPoolExecutor
D='moonshot/wd_rvfirst/'; L='.moonshot-local/'
def tab():
    T={}
    for l in open(L+'berg/M0.60').read().splitlines()[2:]:
        p=l.split()
        if len(p)<44 or p[0]=='Teff':
            if T: break
            continue
        x=list(map(float,p))
        if x[0] in T: break
        T[x[0]]=(x[8],x[41])
    t=np.array(sorted(T)); k=t>7000; return t[k],np.array([T[a] for a in t[k]])
TT,X=tab()
def one(r):
    S=r['source_id']; o=dict(sid=S,P=round(r['period'],2),e=round(r['eccentricity'],3),m2=round(r['m2min'],2)); g=np.linspace(7000,60000,1500)
    d=pd.read_csv(f'{L}uvrv/{S}.csv',comment='#'); d=d[d.radial_velocity.notna()&(d.radial_velocity_error>0)&(d.rv_validity_flag.astype(str).str.lower()=='true')&(d.rv_outlier_condition.fillna(0)==0)]
    t=d.obs_time_rv.values+2455197.5-2457000; v=d.radial_velocity.values; s=d.radial_velocity_error.values
    best=None; tm=np.average(t,weights=1/s**2)
    for P in r['period']+np.linspace(-5,5,81)*r['period_error']:
        x=2*np.pi*(t-tm)/P; A=np.c_[np.ones(len(t)),np.sin(x),np.cos(x)]; C=np.linalg.inv((A.T/s**2)@A); c=C@(A.T@(v/s**2)); q=(((v-A@c)/s)**2).sum()
        if best is None or q<best[0]: best=(q,P,c,C)
    q,P,c,C=best; K=np.hypot(c[1],c[2]); j=max(1,q/(len(t)-4)); sph=np.sqrt(C[1,1]*j)/K/2/np.pi
    tb=tm-np.arctan2(c[2],c[1])/2/np.pi*P  # v=gamma+K sin(2pi(t-tb)/P): rising through gamma = star in front (companion behind)
    sP=min(r['period_error'],sph*P*np.sqrt(12)/np.ptp(t)*P)
    a=215.03*((r['mass_flame']+r['m2min'])*(P/365.25)**2)**(1/3); w=.85*P/np.pi*r['radius_flame']/a
    mu=5*np.log10(100/r['parallax']); MT=r['phot_g_mean_mag']-.42*(r['bp_rp']/.8)-mu; Td=np.interp(-r['MF'],-X[:,1],TT); pred=1e6*10**(-.4*(np.interp(Td,TT,X[:,0])-MT))
    t1,F=np.load(f'{L}uv_tess/{S}.npy'); k=np.isfinite(F)&(abs(F-1)<.03); t1,F=t1[k],F[k]; n=np.round((t1.mean()-tb)/P)
    if len(t1)<500: return {**o,'pred':round(pred),'note':'no data'}
    st=np.hypot(np.hypot(sph*P,sP*abs(n)),r['eccentricity']*P/np.pi*.5); W=max(3*st,w/4)
    def ev(T0):
        nn=np.round((t1-T0)/P); x=t1-T0-nn*P; near=abs(x)<2.5*w; O=[]
        for m in np.unique(nn[near]):
            z=near&(nn==m); q=z&(abs(x)<w/2); b=z&(abs(x)>.65*w)
            if q.sum()>=4 and b.sum()>=6 and (x[b]<0).any() and (x[b]>0).any(): O.append(1e6*(np.median(F[b])-F[q].mean()))
        return np.array(O)
    def scan(ph):
        B=(-9,0,0,0)
        for off in np.arange(-W,W+1e-9,w/4):
            y=ev(tb+ph*P+off)
            if len(y)<3: continue
            sg=max(y.std(ddof=1),1.25*np.median(abs(y-np.median(y)))*1.48)/len(y)**.5+30; m=.5*(np.median(y)+y.mean()); 
            if m/sg>B[0]: B=(m/sg,m,off*24,len(y))
        return B
    b=scan(0); f=scan(.5); nu=np.array([scan(p)[0] for p in np.r_[np.arange(.12,.4,.035),np.arange(.62,.89,.035)]])
    return {**o,'Tuv':round(Td),'pred':round(pred),'win_h':round(W*24,1),'nev':b[3],'behind':round(b[1]),'z':round(b[0],1),'off_h':round(b[2],1),'front':round(f[1]),'zf':round(f[0],1),'nullmax':round(nu.max(),1),'nullmed':round(float(np.median(nu)),1)}
if __name__=='__main__':
    q=pd.read_csv(D+'uv_bright.csv'); q['source_id']=q.source_id.astype('int64')
    a=pd.concat([pd.read_csv(D+'targets_sel.csv'),pd.read_csv(D+'targets_long.csv')]).drop_duplicates('source_id'); R=[{**x,'source_id':int(x['source_id'])} for x in q[['source_id','MF']].merge(a,on='source_id').fillna({'mass_flame':1.,'radius_flame':1.}).to_dict('records')]
    with ProcessPoolExecutor(4) as ex: o=pd.DataFrame(list(ex.map(one,R)))
    o.to_csv(D+'uv_targeted.csv',index=False); pd.set_option('display.width',250); print(o.sort_values('z',ascending=False).to_string(index=False))
