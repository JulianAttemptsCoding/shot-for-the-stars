"""Which body is in front at the TESS dip? Phase-locked and free fits to Gaia DR4 epoch RVs."""
import numpy as np, pandas as pd
d=pd.read_csv('moonshot/wd_rvfirst/epoch_rv_5504808387274770944.csv'); print(d[['rv_validity_flag','outlier_status']].astype(str).value_counts().to_dict())
d=d[d.radial_velocity.notna()&d.radial_velocity_error.notna()&d.obs_time_rv.notna()&(d.rv_validity_flag.astype(str).str.lower().isin(['true','1','t']))]
t=d.obs_time_rv.values+2455197.5; v=d.radial_velocity.values; s=d.radial_velocity_error.values; T0=2457946.8856
def fit(P,tr=None,vr=None,sr=None):
    tt,vv,ss=(t,v,s) if tr is None else (tr,vr,sr); ph=2*np.pi*(tt-T0)/P; A=np.c_[np.ones(len(tt)),-np.sin(ph),np.cos(ph)]; C=np.linalg.inv((A.T/ss**2)@A); x=C@(A.T@(vv/ss**2)); r=(vv-A@x)/ss; return x,C,(r**2).sum(),r
x,C,c,r=fit(10.28636); k=abs(r)<5*max(1,1.4826*np.median(abs(r))); x,C,c,_=fit(10.28636,t[k],v[k],s[k]); j=max(1,c/(k.sum()-3)); e=np.sqrt(np.diag(C)*j)
print('N',len(t),'used',k.sum(),'| gamma K B =',x.round(2),'+-',e.round(2),'chi2r',round(c/(k.sum()-3),2)); print('verdict: K<0 -> companion BEHIND star at dip' if x[1]<0 else 'verdict: K>0 -> companion IN FRONT at dip','| phase of behind-conjunction rel. to dip',round(np.arctan2(-x[2],-x[1])/2/np.pi,4))
Ps=np.linspace(2,40,60000); ch=np.array([fit(P,t[k],v[k],s[k])[2] for P in Ps[::4]]); print('best free period (blind)',round(Ps[::4][ch.argmin()],3))
