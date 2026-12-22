"""Depth at companion-in-front vs companion-behind for every hit. Ordinary star: front dip >> back dip. White dwarf: front flat."""
import numpy as np,pandas as pd,os
H=pd.read_csv('moonshot/selflens/hits_BACK.csv').set_index('source_id'); T=pd.read_csv('moonshot/selflens/targets_back.csv').set_index('source_id'); F=pd.read_csv('moonshot/selflens/plan_FRONT.csv'); o=[]
def dips(fn,Tc,P,W,win):
    if not os.path.exists(fn): return []
    z=np.load(fn); t,f=z['t'],z['f']; O=[]
    if not len(t): return O
    for n in range(int((t.min()-Tc)/P)-1,int((t.max()-Tc)/P)+2):
        x=t-Tc-n*P; b=None; cover=(abs(x)<win).sum()/(2*win*144)
        if cover<.5: continue
        for c in np.arange(-win,win+.01,1/24):
            i=abs(x-c)<.42*W; s=(abs(x-c)>.65*W)&(abs(x-c)<2.*W)
            if i.sum()<4 or (s&(x<c)).sum()<5 or (s&(x>c)).sum()<5: continue
            q=np.polyfit(x[s]-c,f[s],1); d=1e6*(1-np.mean(f[i]/np.polyval(q,x[i]-c)))
            if b is None or d>b[0]: b=(d,c,1e6*np.std(f[s]-np.polyval(q,x[s]-c)))
        if b: O.append(b)
    return O
for g,h in H.iterrows():
    r=T.loc[g]; W=max(r.T14_h/24*.85,.12); win=max(.3,min(1.5*r.sT,1.2)); f=dips(f'.moonshot-local/sl_front/{g}.npz',r.Tfront+h['shift'],r.period,W,win) if g in set(F.source_id) else []; B=dips(f'.moonshot-local/sl_back/{g}.npz',r.Tback+h['shift'],r.period,W,win); o.append(dict(source_id=g,G=r.phot_g_mean_mag,bp_rp=r.bp_rp,P=r.period,e=r.eccentricity,M1=r.mass_flame,R1=r.radius_flame,m2=r.m2min,sT=r.sT,nev=h.nev,Z=h.Z,back_clipped=h.ppm,back=np.median([x[0] for x in B]) if B else np.nan,back_all=str([int(x[0]) for x in B][:8]),shift=h['shift'],nfront=len(f),front=np.median([x[0] for x in f]) if f else np.nan,front_min=min([x[0] for x in f]) if f else np.nan,rms=np.median([x[2] for x in f]) if f else np.nan))
d=pd.DataFrame(o); d['kind']=np.where(d.nfront==0,'no front data',np.where(d.front>3*d.back.clip(lower=1500),'EB (deep front)',np.where(d.front<.5*d.back,'WD-like','unclear'))); d.to_csv('moonshot/selflens/classified.csv',index=False); print(d.kind.value_counts().to_dict()); pd.set_option('display.width',240)
for k in ('WD-like','no front data','unclear'): print('\n',k); print(d[(d.kind==k)&(d.back<20000)].sort_values('Z',ascending=False).head(40)[['source_id','G','bp_rp','P','e','M1','R1','m2','sT','nev','Z','back','shift','nfront','front','rms']].round(2).to_string(index=False))
