"""Exploratory counterexample saved for a follow-up. The two filters share observations."""
import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle
from phot import sample,qlp,sectors,here,raw
def main():
    r=sample.iloc[7]
    assert r.source_id=='5786356760685928704'
    d=pd.read_csv(raw/'rv7.csv')
    m=d.rv_validity_flag&(d.outlier_status==0)
    flagged=d.radial_velocity_status&(3<<55)!=0
    rows=[]
    def add(k,t,ls,f1,f2):
        fr,pw=ls.autopower(minimum_frequency=f1,maximum_frequency=f2,samples_per_peak=25)
        rows.append(dict(series=k,n=len(t),peak=1/fr[pw.argmax()],peak_power=pw.max(),power_5d=ls.power(1/r.period),power_1d6=ls.power(1/1.60385)))
    for name,b in [('clean',d[m&~flagged]),('include_blends',d[m])]:
        t=b.obs_time_rv.values-2739.375
        ls=LombScargle(t,b.radial_velocity.values,b.radial_velocity_error.values)
        add(name,t,ls,.04,1.5)
    for sector in sectors(r):
        s=int(sector['sector'])
        t,f=qlp(r,s)
        keep=(f>np.quantile(f,.01))&(f<np.quantile(f,.99))
        t=t[keep];f=f[keep]
        f-=np.polyval(np.polyfit(t-t.mean(),f,2),t-t.mean())
        add(str(s),t,LombScargle(t,f),.13,8)
    pd.DataFrame(rows).to_csv(here/'southern.csv',index=False)
    print(pd.DataFrame(rows).round(5).to_string(index=False))
if __name__=='__main__': main()
