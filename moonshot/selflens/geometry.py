"""rho = r(front)/r(back) = (1-e sin w)/(1+e sin w). An ordinary star of radius k R1 occulted behind (b_back < 1+k) can only miss the front eclipse if rho*b_back > 1+k, so rho<=1 is decisive.
Brightness test: back depth vs the occultation depth of a main-sequence star of m2min (Pecaut & Mamajek-like M_I table) and of the primary's own M_I."""
import numpy as np,pandas as pd
d=pd.read_csv('moonshot/selflens/classified.csv').set_index('source_id'); T=pd.read_csv('moonshot/selflens/targets_back.csv').set_index('source_id'); w=np.radians(T.arg_periastron.loc[d.index]); es=d.e*np.sin(w); d['rho']=(1-es)/(1+es); d['e_err']=T.eccentricity_error.loc[d.index]; d['w']=T.arg_periastron.loc[d.index]
m=np.array([.40,.50,.57,.62,.66,.70,.78,.88,.98,1.06]); MI=np.array([8.6,7.65,7.05,6.65,6.4,6.05,5.45,4.95,4.45,4.0])   # approximate M_I of MS stars
MG=d.G+5*np.log10(T.parallax.loc[d.index])-10; MI1=MG-.45-.35*(d.bp_rp-.8); d['ms_ppm']=1e6*10**(-.4*(np.interp(d.m2,m,MI)-MI1)); d['ratio']=d.back/d.ms_ppm
for k in ('EB (deep front)','WD-like'): x=d[d.kind==k]; print(k,len(x),'rho quartiles',x.rho.quantile([0,.25,.5,.75,1]).round(2).tolist(),'back/MS-expected quartiles',x.ratio.quantile([0,.25,.5,.75,1]).round(3).tolist())
d.to_csv('moonshot/selflens/classified.csv'); q=d[(d.kind!='EB (deep front)')&((d.rho<1.1)|(d.ratio<.12))].sort_values('ratio'); pd.set_option('display.width',240); print(q[['G','P','e','e_err','rho','M1','R1','m2','nev','Z','back','back_all','ms_ppm','ratio','shift','sT','nfront','front','rms','kind']].round(3).to_string())
