"""Stars whose deepest dip lies near companion-behind (|phase|>.44 in search_results, depth>3000 ppm): re-measure with per-event baselines, a blind quality cut and an
off-eclipse null, at the best phase near behind AND near front. Phase 0 = companion in front (Gaia SB1 ephemeris). Controls: CTOI 290048573 and TOI-5307 are in the red sample."""
import glob,numpy as np,pandas as pd
from concurrent.futures import ProcessPoolExecutor
d=pd.concat([pd.read_csv(f) for f in glob.glob('moonshot/wd_rvfirst/search_results*.csv')]); d=d[(d.best_ppm>3000)&(abs(abs(d.best_phase)-.5)<.06)].drop_duplicates('source_id')
T=pd.concat([pd.read_csv(f) for f in glob.glob('moonshot/wd_rvfirst/targets_*.csv')]).drop_duplicates('source_id').set_index('source_id')
def one(s):
    try:
        r=T.loc[s]; F=[f for f in glob.glob(f'.moonshot-local/*_tess/{s}.npy')]
        if not F: return dict(s=s,note='no cache')
        a=max((np.load(f).astype(float) for f in F),key=lambda z:z.shape[1]); t,f=a[:,np.isfinite(a).all(0)]; b=np.floor(t*144).astype(int); _,i=np.unique(b,return_inverse=True); n=np.bincount(i); t=np.bincount(i,t)/n; f=np.bincount(i,f)/n
        P=r.period; e,w=r.eccentricity,np.radians(r.arg_periastron); tp=r.t_periastron+936.875
        def tc(nu): E=2*np.arctan(np.sqrt((1-e)/(1+e))*np.tan(nu/2)); return tp+(E-e*np.sin(E))/2/np.pi*P
        a_=215.03*((r.mass_flame+r.m2min)*(P/365.25)**2)**(1/3); D=P*r.radius_flame/a_/np.pi; tF,tB=tc(np.pi/2-w),tc(3*np.pi/2-w)
        def dep(t0):
            N=np.round((t-t0)/P); x=(t-t0-N*P)/D; o=[]
            for j in np.unique(N[abs(x)<.35]):
                m=(N==j)&(abs(x)<2.6); B=m&(abs(x)>.62); q=m&(abs(x)<.35)
                if q.sum()<2 or (B&(x<0)).sum()<3 or (B&(x>0)).sum()<3: continue
                p=np.polyfit(x[B],f[B],2); o.append((1e6*(1-np.mean(f[q]/np.polyval(p,x[q]))),1e6*np.std(f[B]/np.polyval(p,x[B])-1)))
            return np.array(o).reshape(-1,2)
        step=min(.25*D/P,.02); ph=np.arange(0,1,step); E=[dep(tB+c*P) for c in ph]; m=np.nanmedian(np.concatenate(E)[:,1]); v=np.array([(lambda z:np.median(z) if len(z)>1 else np.nan)(z[z[:,1]<2.5*m,0]) for z in E])
        bF=((tF-tB)/P)%1; cd=lambda c:np.minimum(abs(ph-c)%1,1-abs(ph-c)%1); nb,nf=cd(0)<.05,cd(bF)<.05; off=~(cd(0)<.1)&~(cd(bF)<.1); sd=1.48*np.nanmedian(abs(v[off]-np.nanmedian(v[off]))); g=np.nanmax(v[nb]); h=np.nanmax(v[nf]); kb=np.nanargmax(np.where(nb,v,np.nan)); return dict(s=s,G=r.phot_g_mean_mag,P=P,e=e,M1=r.mass_flame,m2=r.m2min,R1=r.radius_flame,behind=g,at=((ph[kb]+.5)%1)-.5,n=int((E[kb][:,1]<2.5*m).sum()),front=h,sd=sd,offmax=np.nanmax(v[off]),zb=g/sd,zf=h/sd)
    except Exception as ex: return dict(s=s,note=f'{type(ex).__name__} {ex}'[:60])
if __name__=='__main__':
    L=list(d.source_id)+[2581395161599229952]
    with ProcessPoolExecutor(4) as ex: o=pd.DataFrame(ex.map(one,L,chunksize=4))
    o.to_csv('moonshot/wd_rvfirst/deep_behind.csv',index=False); pd.set_option('display.width',230); print(o.note.value_counts() if 'note' in o else 'no errors'); q=o[(o.zb>5)&(o.behind>1.2*o.offmax)].sort_values('zb',ascending=False); print(len(o),'tested; behind dip >5 sd and above every off phase:',len(q)); print(q.drop(columns=[c for c in ['note'] if c in q]).round(3).to_string(index=False))
