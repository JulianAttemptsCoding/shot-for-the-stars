"""Design a discriminating epoch across tied period profiles. No new measurements."""
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.time import Time
HERE=Path(__file__).resolve().parent
P=2.486734591567
T0=1599.228596533
n=np.arange(-1690,1950)
times=T0+n*P
dates=Time(times+2457000,format='jd',scale='tdb').isot
year=np.array([int(s[:4]) for s in dates])
models=['linked','intrinsic','jump']
allfits=pd.concat([pd.read_csv(HERE/(name+'.csv')) for name in ('profiles','main')])
allfits=allfits[allfits.model.isin(models)].copy()
allfits['delta']=allfits.loss-allfits.groupby(['test','model']).loss.transform('min')

def calc(row):
    line=row.b0+row.b1*n/600
    if row.model=='jump':
        return line+row.b2*np.maximum(0,n-row.setting)/600
    rad=times*(2*np.pi/row.setting)
    return line+row.b2*np.sin(rad)+row.b3*np.cos(rad)

def band(group):
    a=np.array([calc(r) for r in group.itertuples()])
    return a.min(axis=0),a.max(axis=0)

def distance(a,b):
    return np.maximum(a[0]-b[1],b[0]-a[1])

def main():
    checks=pd.read_csv(HERE/'forecast.csv')
    rows=[]
    for margin in [1,4,9]:
        chosen=allfits[allfits.delta<=margin]
        bounds={m:band(chosen[chosen.model==m]) for m in models}
        combined=band(chosen[chosen.model!='jump'])
        a=distance(combined,bounds['jump'])
        b=distance(bounds['linked'],bounds['intrinsic'])
        for name,i in [('gap 2010-2014',(year>=2010)&(year<=2014)),('next 2027-2031',(year>=2027)&(year<=2031)),
                       ('reference',n==1226),('near 2027',year==2027)]:
            for label,gap in [('jump / cyclic',a),('linked / intrinsic',b)]:
                k=np.flatnonzero(i)[gap[i].argmax()]
                r=dict(margin=margin,window=name,contrast=label,cycle=n[k],reference_tdb=dates[k],
                       gap_min=gap[k],n_profiles=len(chosen))
                for m in models:r[m+'_lo'],r[m+'_hi']=bounds[m][0][k],bounds[m][1][k]
                rows.append(r)
    for r in pd.read_csv(HERE/'main.csv').itertuples():
        if r.model in models:
            refs=checks[(checks.model==r.model)&(checks.test==r.test)]
            assert len(refs)==6
            np.testing.assert_allclose(calc(r)[refs.cycle.to_numpy()-n[0]],refs.offset_min,atol=1e-5)
    out=pd.DataFrame(rows)
    out.to_csv(HERE/'windows.csv',index=False,float_format='%.6f')
    print(out[out.margin==4].iloc[:,:7].round(3).to_string(index=False))
if __name__=='__main__':main()
