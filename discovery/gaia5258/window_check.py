"""Verify the two nominated Fourier fits and quantify degeneracy at sampled epochs."""
from recovery import ROOT, SEED, fixed, visits
from astropy.timeseries import LombScargle
import numpy as np
import pandas as pd


def correlation(d):
    w=d.sigma.to_numpy()**-2
    a=d.TESS.to_numpy()
    b=d.SB1.to_numpy()
    x=a-np.average(a,weights=w)
    y=b-np.average(b,weights=w)
    return np.sum(x*y*w)/np.sqrt(np.sum(w*x*x)*np.sum(w*y*y))


def main():
    d,f=visits()
    y,e,t=[d[col].to_numpy() for col in ['observed','sigma','obs_time_rv']]
    t=t-t.min()
    base=np.sum(((y-np.average(y,weights=e**-2))/e)**2)
    for h in (1,2):
        chi,_=fixed(t,e,y,f,h)
        independent=LombScargle(t,y,dy=e,nterms=h).power(f,method='chi2')
        np.testing.assert_allclose(chi,base*(1-independent),rtol=0,atol=1e-6)
    b=pd.read_csv(ROOT/'comparison.csv',dtype={'transit_id':str}).query('valid')
    print('prediction correlation at retained/valid visits',correlation(d),correlation(b))
    diff=abs(b.TESS-b.SB1)
    for cut in [b.clean,~b.clean]:
        print('N, median disagreement, count above 80 km/s',cut.sum(),np.median(diff[cut]),sum(diff[cut]>80))
    # The retained subset was selected by pipeline flags. This is a sensitivity
    # check on the actual predictions, not a randomization p-value.
    rng=np.random.default_rng(SEED)
    subsets=np.argsort(rng.random((10000,len(b))),axis=1)[:,:len(d)]
    a,c,w=(b[col].to_numpy()[subsets] for col in ['TESS','SB1','sigma'])
    w=w**-2
    a=a-np.average(a,axis=1,weights=w)[:,None]
    c=c-np.average(c,axis=1,weights=w)[:,None]
    corr=(w*a*c).sum(1)/np.sqrt((w*a*a).sum(1)*(w*c*c).sum(1))
    print('random 16 from 25, correlation percentiles 5/50/95',np.percentile(corr,[5,50,95]))


if __name__=='__main__':
    main()
