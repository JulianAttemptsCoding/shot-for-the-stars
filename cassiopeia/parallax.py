"""Catalogue parallax correction and internal stability checks."""
from pathlib import Path
import numpy as np
import pandas as pd
here=Path(__file__).resolve().parent
g=pd.read_csv(here/'data/fresh20282.csv')
assert len(g)==18 and g.tentative_parallax_bias.notna().all()
rows=[]
for key,d in [('all',g),('no_multiple_peaks',g[g.ipd_frac_multi_peak==0]),('bright',g[g.phot_g_mean_mag<17]),('fainter',g[g.phot_g_mean_mag>=17])]:
    for subtract in [0,1]:
        p=d.parallax-subtract*d.tentative_parallax_bias
        w=1/d.parallax_error**2
        mu=np.average(p,weights=w)
        loo=(mu*w.sum()-p*w)/(w.sum()-w)
        rows.append([key,subtract,len(d),mu,w.sum()**-.5,((p-mu)**2*w).sum(),p.median(),loo.min(),loo.max(),1/mu,1/p.median(),10-5*np.log10(mu)])
t=pd.DataFrame(rows,columns='sample corrected n mean formal_se chi2 median loo_min loo_max inverse_mean_kpc inverse_median_kpc modulus'.split())
print(t.round(5).to_string(index=False))
t.to_csv(here/'results/parallax_bias.csv',index=False,float_format='%.6f')
assert abs(t.iloc[1]['mean']-.283)<.0001
