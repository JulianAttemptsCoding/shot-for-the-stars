"""Search a fixed frequency grid for each velocity series. Shuffle velocities with their errors."""
import os
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[k]='1'
from pathlib import Path
import pandas as pd
import numpy as np
from astropy.timeseries import LombScargle

ROOT=Path(__file__).resolve().parent
B=2047
def test(d,star):
    x=d.loc[d.rv_validity_flag & ~d.rv_assumed_sb2 & (d.radial_velocity_error>0)].dropna(subset=['radial_velocity','obs_time_rv'])
    if len(x)<12:return dict(n=len(x))
    t=x.obs_time_rv.to_numpy(float)
    y=x.radial_velocity.to_numpy(float)
    err=x.radial_velocity_error.to_numpy(float)
    t=t-t.min()
    f=np.arange(1/1200,4,1/(6*t.max()))
    rng=np.random.default_rng(int(star))
    def maximum(idx):
        power=LombScargle(t,y[idx],err[idx]).power(f,method='fast',assume_regular_frequency=True,method_kwds={'trig_sum_kwds':{'oversampling':8}})
        j=np.nanargmax(power)
        return power[j],1/f[j]
    peak,p=maximum(np.arange(len(t)))
    # Record a fixed number of draws regardless of the apparent significance.
    noise=np.array([maximum(rng.permutation(len(t)))[0] for i in range(B)])
    return dict(n=len(x),period=p,peak=peak,exceed=int((noise>=peak).sum()),B=B,p_emp=(1+(noise>=peak).sum())/(B+1),q99=np.quantile(noise,.99),maxnull=noise.max())

def main():
    output=ROOT/'blind'
    output.mkdir(exist_ok=True)
    paths=list((ROOT/'epochs').glob('p*.csv'))
    for path in sorted(paths,key=lambda p:(p.stem not in ('p12','p28','p15'),p.stem)):
        for s,d in pd.read_csv(path,dtype={'source_id':str}).groupby('source_id'):
            dst=output/(s+'.csv')
            if dst.exists():continue
            row=dict(pair=path.stem,star=s,**test(d,s))
            pd.DataFrame([row]).to_csv(dst,index=False)
            print(row,flush=True)
if __name__=='__main__':
    main()
