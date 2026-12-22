"""Fetch Gaia DR4 epoch RVs and say which body is in front at a photometric ephemeris. usage: rv_check.py sid P T0(BTJD)"""
import sys,io,os,zipfile,requests,numpy as np,pandas as pd
S,P,T0=sys.argv[1],float(sys.argv[2]),float(sys.argv[3])+2457000; fn=f'moonshot/wd_rvfirst/epoch_rv_{S}.csv'
if not os.path.exists(fn):
    c=requests.post('https://gea.esac.esa.int/data-server/data',data={'RETRIEVAL_TYPE':'EPOCH_PARAMETERS_RVS_SINGLE','ID':f'Gaia DR4 {S}','FORMAT':'csv','RELEASE':'Gaia DR4','DATA_STRUCTURE':'DATAMODEL_STANDARD'},timeout=90).content
    if c[:2]==b'PK': z=zipfile.ZipFile(io.BytesIO(c)); c=z.read(z.namelist()[0])
    open(fn,'wb').write(c)
d=pd.read_csv(fn,comment='#'); d=d[d.radial_velocity.notna()&(d.radial_velocity_error>0)&(d.rv_validity_flag.astype(str).str.lower()=='true')&(d.rv_outlier_condition.fillna(0)==0)]
t=d.obs_time_rv.values+2455197.5; v=d.radial_velocity.values; s=d.radial_velocity_error.values
def fit(P,h=1):
    x=2*np.pi*(t-T0)/P; A=np.c_[[np.ones(len(t))]+[g(k*x) for k in range(1,h+1) for g in (np.sin,np.cos)]].T; C=np.linalg.inv((A.T/s**2)@A); c=C@(A.T@(v/s**2)); return c,np.sqrt(np.diag(C)),(((v-A@c)/s)**2).sum()/(len(t)-A.shape[1])
c,e,x2=fit(P); K=np.hypot(c[1],c[2]); print(S,'N',len(t),'K %.2f chi2r %.2f'%(K,x2),'| dip:', 'companion BEHIND' if c[1]>0 else 'companion IN FRONT','| offset from exact conjunction, phase %.4f +- %.4f'%(np.arctan2(c[2],abs(c[1]))/2/np.pi,e[2]/K/2/np.pi),'| 2nd harmonic/K %.3f'%(np.hypot(*fit(P,2)[0][3:5])/K))
