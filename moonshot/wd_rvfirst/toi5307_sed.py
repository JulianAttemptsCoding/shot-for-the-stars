"""TOI-5307: WD magnitudes = host magnitude (Pan-STARRS) x MuSCAT2 occultation depth in g,r,i,z -> Teff and mass from Montreal DA tables at the Gaia distance."""
import numpy as np
from astroquery.mast import Catalogs
P=Catalogs.query_region('15.88655 9.91391',radius=.0008,catalog='Panstarrs',data_release='dr2',table='mean'); P=P[np.argsort(P['iMeanPSFMag'])] if len(P) else P
print(P['objID','gMeanPSFMag','rMeanPSFMag','iMeanPSFMag','zMeanPSFMag','gMeanApMag','rMeanApMag','iMeanApMag','zMeanApMag','qualityFlag'][:3])
D=np.array([[18.60,6.70,3.99,2.91],[16.91,6.09,3.41,3.38]])*1e-3; d=D.mean(0); s=np.maximum(abs(D[0]-D[1])/2,.05*d)  # depth = Fwd/(Fwd+Fstar)
import sys as _s; _s.path.insert(0,'moonshot/wd_rvfirst'); from da_models import table
mu=5*np.log10(1000/9.38/10); 
import pandas as pd; r=pd.read_csv('moonshot/wd_rvfirst/targets_red.csv').set_index('source_id').loc[2581395161599229952]; mu=5*np.log10(100/r.parallax)
for kind in ('PSF','Ap'):
    h=np.array([float(P[0][f'{b}Mean{kind}Mag']) for b in 'griz'])
    if not np.all(h>0): print(kind,'bad',h); continue
    m=h-2.5*np.log10(d); e=np.hypot(1.086*s/d,.05); print(kind,'host',h.round(2),'WD griz',m.round(2),'+-',e.round(2),'g-r %.2f'%(m[0]-m[1]))
    for M in ('0.55','0.60','0.65'):
        T,_x=table(M); X=np.c_[tuple(_x[b] for b in ('g','r','i','z','NUV'))]; g=np.linspace(4000,20000,1601); Y=np.array([np.interp(g,T,X[:,j]) for j in range(5)]); c=(((Y[:4]+mu-m[:,None])/e[:,None])**2).sum(0); k=c.argmin(); ok=g[c<c[k]+1]; off=((Y[:4]+mu-m[:,None])/e[:,None]**2).sum(0)/(1/e**2).sum(); c2=(((Y[:4]+mu-m[:,None]-off)/e[:,None])**2).sum(0); j=c2.argmin()
        print('  M',M,'T %.0f [%.0f, %.0f] chi2 %.1f/3'%(g[k],ok.min(),ok.max(),c[k]),'| radius free: T %.0f, R x%.2f, chi2 %.1f/2'%(g[j],10**(.2*off[j]),c2[j]),'| NUV predicted %.1f (GALEX 20.06)'%(Y[4,k]+mu))
