import pandas as pd,numpy as np
from scipy.optimize import brentq
D='wd_rvfirst/'; d=pd.read_csv(D+'sb1_wide.csv').drop_duplicates('source_id'); print('SB1',len(d)); d['MG']=d.phot_g_mean_mag+5*np.log10(d.parallax/100)
# main-sequence mass/radius from M_G when FLAME is missing (Pecaut & Mamajek dwarfs)
mg=[3.0,4.0,5.0,6.0,7.0,8.0,9.0,10.,11.]; mm=[1.40,1.15,.97,.83,.70,.60,.50,.40,.28]; rr=[1.6,1.25,.95,.78,.68,.60,.50,.40,.29]
d['mass_flame']=d.mass_flame.fillna(pd.Series(np.interp(d.MG,mg,mm),d.index)); d['radius_flame']=d.radius_flame.fillna(pd.Series(np.interp(d.MG,mg,rr),d.index))
d=d[(d.MG>3)&(d.radius_flame<1.7)&(d.MG>2.2*d.bp_rp+1.5)]
fm=1.0361e-7*d.k1**3*d.period*(1-d.eccentricity**2)**1.5; d['m2min']=[brentq(lambda m:m**3/(a+m)**2-f,1e-4,60) for f,a in zip(fm,d.mass_flame)]
d=d[d.m2min.between(.3,1.4)]; old=set(pd.read_csv(D+'targets_sel.csv').source_id)|set(pd.read_csv(D+'targets_long.csv').source_id); d=d[~d.source_id.isin(old)]
d['ptr']=d.radius_flame/(215.03*((d.mass_flame+d.m2min)*(d.period/365.25)**2)**(1/3)); d.to_csv(D+'targets_wide.csv',index=False)
print('wide new',len(d),'| expected eclipsing if all WD',round(d.ptr.sum()),'| bp_rp>1.2',(d.bp_rp>1.2).sum(),'| m2min>M1 (dark for sure)',(d.m2min>d.mass_flame).sum(),'| m2>.8 M1',(d.m2min>.8*d.mass_flame).sum()); print(d[['phot_g_mean_mag','bp_rp','period','m2min']].describe().round(2).to_string())
