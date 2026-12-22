import pandas as pd, numpy as np
from scipy.optimize import brentq
d=pd.read_csv('wd_rvfirst/sb1_long.csv'); d['MG']=d.phot_g_mean_mag+5*np.log10(d.parallax/100)
d=d[(d.MG>3.2)&(d.radius_flame.fillna(1)<1.5)].copy(); M=d.mass_flame.fillna(1.); fm=1.0361e-7*d.k1**3*d.period*(1-d.eccentricity**2)**1.5
d['m2min']=[brentq(lambda m:m**3/(a+m)**2-f,1e-4,50) for f,a in zip(fm,M)]; d=d[d.m2min.between(.45,1.4)]
d['ptr']=d.radius_flame.fillna(1.)/(215.03*((M.loc[d.index]+d.m2min)*(d.period/365.25)**2)**(1/3)); d=d.sort_values('ptr',ascending=False)
d.to_csv('wd_rvfirst/targets_long.csv',index=False); open('../.moonshot-local/wdlong_ids.txt','w').write(','.join(map(str,d.source_id)))
q=d[(abs(d.period-19.54)<.05)]; print(len(d),'sum ptr',round(d.ptr.sum(),1)); print(q[['source_id','phot_g_mean_mag','period','m2min','ra','dec']].to_string())
