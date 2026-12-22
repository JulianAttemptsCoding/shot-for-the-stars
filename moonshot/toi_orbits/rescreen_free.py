"""Re-screen of all TOIs and CTOIs for reversed timing, using the RV data's OWN period (scanned within the listed period's uncertainty) instead of the
listed ephemeris. The listed transit epoch (one time, usually good to minutes) is then compared with the RV conjunctions."""
import sys,glob,numpy as np,pandas as pd
def load(f): 
    e=pd.read_csv(f,dtype={'source_id':str},low_memory=False); ok=(e.rv_validity_flag.astype(str).str.lower()=='true')&np.isfinite(e.radial_velocity)&(e.radial_velocity_error>0)&(e.rv_outlier_condition.fillna(0)==0); return {k:(g.obs_time_rv.values+2455197.5,g.radial_velocity.values,g.radial_velocity_error.values) for k,g in e[ok].groupby('source_id')}
def run(kind):
    if kind=='TOI':
        t=pd.read_csv('gaia_transits/data/toi.txt',sep='|',dtype=str); n=lambda c:pd.to_numeric(t[c],errors='coerce'); d=pd.DataFrame(dict(name=t['TOI'],tic=t['TIC ID'],disp=t['TFOPWG Disposition'],P=n('Period (days)'),eP=n('Period (days) err'),T0=n('Epoch (BJD)'),depth=n('Depth (ppm)'),M=n('Stellar Mass (M_Sun)'))); ids=pd.read_csv('toi_orbits/data/toi_gaia_rvs.csv',dtype={'tic':str,'gaia':str})[['tic','gaia']]; G=load('toi_orbits/data/epoch_rv.csv.gz')
    else:
        t=pd.read_csv('gaia_transits/data/ctoi.txt',sep='|',dtype=str); n=lambda c:pd.to_numeric(t[c],errors='coerce'); d=pd.DataFrame(dict(name=t['CTOI'],tic=t['TIC ID'],disp=t['User Disposition'],P=n('Period (days)'),eP=n('Period (days) Error'),T0=n('Transit Epoch (BJD)'),depth=n('Depth ppm'),M=n('Stellar Mass (M_Sun)') if 'Stellar Mass (M_Sun)' in t else np.nan)); ids=pd.read_csv('ctoi_rv/data/ctoi_gaia_rvs.csv',dtype={'tic':str,'gaia':str})[['tic','gaia']]; G=load('toi_orbits/data/epoch_rv.csv.gz'); [G.update(load(f)) for f in glob.glob('ctoi_rv/data/*epoch_rv*.csv.gz')]
    d=d.merge(ids.drop_duplicates('tic'),on='tic'); o=[]; miss=0
    for r in d.itertuples():
        g=G.get(r.gaia)
        if g is None: miss+=1; continue
        t,v,s=g
        if len(t)<10 or not r.P>0 or not np.isfinite(r.T0): continue
        w=1/s**2; span=np.ptp(t); tm=np.average(t,weights=w); c0=(w*(v-np.average(v,weights=w))**2).sum()
        if c0/(len(t)-1)<4: continue
        for mult in (1,2,.5):
            P0=r.P*mult; h=max(5*(r.eP*mult if r.eP>0 else 0),3e-3*P0); h=min(h,.01*P0); st=.08*P0**2/span; Ps=np.arange(P0-h,P0+h+st,st); B=None
            for P in np.r_[Ps]:
                x=2*np.pi*(t-tm)/P; A=np.c_[np.ones(len(t)),np.sin(x),np.cos(x)]; N=(A.T*w)@A
                try: c=np.linalg.solve(N,A.T@(w*v))
                except Exception: continue
                q=(w*(v-A@c)**2).sum()
                if B is None or q<B[0]: B=(q,P,c,N)
            if B is None: continue
            q,P,c,N=B; k=len(t)-4; x2=q/k; K=np.hypot(c[1],c[2]); C=np.linalg.inv(N)*max(1,x2); eK=np.sqrt(C[1,1])
            if K<8*eK or x2>8 or (c0-q)/max(1,x2)<60: continue
            tb=tm-np.arctan2(c[2],c[1])/2/np.pi*P; sP=eK/K/2/np.pi*P*np.sqrt(12)/span*P; ph=((r.T0-tb)/P+.5)%1-.5; ep=np.hypot(eK/K/2/np.pi,abs(r.T0-tm)/P*sP/P)
            M=r.M if r.M>0 else 1.; m=.3
            for _ in range(60): m=(1.0361e-7*K**3*P*(M+m)**2)**(1/3)
            o.append(dict(kind=kind,name=r.name if False else r[1],tic=r.tic,gaia=r.gaia,disp=r.disp,mult=mult,P=P,listedP=r.P,n=len(t),K=K,eK=eK,chi2=x2,phase_from_behind=ph,phase_err=ep,depth=r.depth,M1=M,m2=m))
    print(kind,'candidates',len(d),'no epoch RVs loaded',miss,'orbits',len(o)); return o
o=pd.DataFrame(run(sys.argv[1])); o=o.sort_values('chi2').drop_duplicates(['name']); o.to_csv(f'toi_orbits/data/rescreen_{sys.argv[1]}.csv',index=False)
z=o[(o.phase_from_behind.abs()<.06+2*o.phase_err)&(o.phase_err<.08)]; f=((o.phase_from_behind.abs()-.5).abs()<.06+2*o.phase_err)&(o.phase_err<.08); print('usable phase',(o.phase_err<.08).sum(),'in front',f.sum(),'BEHIND',len(z)); pd.set_option('display.width',220); print(z.round(3).drop(columns=['gaia','kind']).to_string(index=False))
