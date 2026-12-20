"""TYC 8939-2139-1 candidate companion. All velocities in km/s."""
import numpy as np
import pandas as pd
from scipy.stats import chi2
from astropy.constants import GM_sun, au
import mass_epochs

ROOT = mass_epochs.HERE
PRIM, SEC = '5248201103707836928', '5248201030692192896'
DATA = ROOT/'checks'/f'epochs_{SEC}.csv'


def estimate(x, err):
    weights = err**-2
    mean = np.average(x, weights=weights)
    statistic = np.sum(weights*(x-mean)**2)
    return dict(n=len(x),mean=mean,se=1/np.sqrt(weights.sum()),median=np.median(x),
                low=x.min(),high=x.max(),chi2=statistic,p=chi2.sf(statistic,len(x)-1))


def main():
    if not DATA.exists():
        mass_epochs.SOURCE, mass_epochs.DATA = SEC, DATA
        mass_epochs.extract()
    d = pd.read_csv(DATA,dtype={'source_id':str,'transit_id':str})
    assert set(d.source_id)=={SEC} and d.transit_id.is_unique
    assert not d.rv_assumed_sb2.any() and not d.emission_lines.any()
    s = pd.read_csv(ROOT/'checks'/f'rvstats_{SEC}.csv',dtype={'source_id':str}).iloc[0]
    assert s.source_id==SEC and s.rv_single_method_used==2
    a = pd.read_csv(ROOT/'audit.csv',dtype={'primary':str,'secondary':str})
    pair = a[(a.primary==PRIM)&(a.secondary==SEC)]
    assert len(pair)==1
    p = pair.iloc[0]
    finite = d.radial_velocity.notna()
    valid = d.rv_validity_flag
    assert valid.equals(d.rv_invalid_reason==0)
    assert set(d.rv_invalid_reason[~finite])=={2048}
    assert set(d.rv_invalid_reason[~valid & finite])=={512}
    flags = d.radial_velocity_status.to_numpy(dtype=np.int64)
    assert not ((flags>>55)&1).any()
    blend = ((flags>>56)&1).astype(bool)
    robust = finite & ((d.outlier_status & 1)==0)
    assert finite.sum()==s.rv_nb_stat_transits==s.rv_nb_transits
    assert (finite & blend).sum()==s.rv_nb_deblended_transits
    assert robust.sum()==s.rv_nb_stat_transits_robust and (robust & valid).equals(valid)
    clean = valid & ~blend & (d.outlier_status==0)
    print('transits, numerical, robust, valid, clean',len(d),finite.sum(),robust.sum(),valid.sum(),clean.sum())
    x,err = d.radial_velocity,d.radial_velocity_error
    assert np.all(err[finite]>0)
    low,high = x[robust].idxmin(),x[robust].idxmax()
    print('extreme IDs',d.transit_id[low],d.transit_id[high], 'invalid min, deblended max',
          not valid[low],blend[high])
    groups = {'robust':robust,'valid':valid,'clean':clean,'deblended_valid':valid & blend,
              'valid_drop_max':valid & (d.index!=high)}
    results = {}
    for label,mask in groups.items():
        row = estimate(x[mask].to_numpy(),err[mask].to_numpy())
        row.update(delta=row['mean']-p.gamma,sigma=np.hypot(row['se'],p.gamma_err))
        results[label]=row
    r=results['robust']
    np.testing.assert_allclose([r['median'],r['high']-r['low'],r['p']],
                               [s.rv_median_robust,s.rv_amplitude_robust,s.rv_chisq_pvalue],atol=2e-6)
    table=pd.DataFrame(results).T
    table.to_csv(ROOT/'tyc_velocity.csv',index_label='sample')
    print(table[['n','mean','se','median','delta','sigma','p']].round(4).to_string())
    loo=[estimate(x[clean & (d.index!=i)].to_numpy(),err[clean & (d.index!=i)].to_numpy())['mean']
         for i in d.index[clean]]
    print('clean leave-one-out mean range',min(loo),max(loo))
    c=results['clean']
    print('clean delta 95% normal interval',c['delta']+np.array([-1,1])*1.96*c['sigma'])
    # Escape inequalities at fixed observed transverse speed and projected separation.
    scale=2*GM_sun.value/(p.au*au.value)/1e6
    # The parent screen rounds 2 GM_sun to 1774 in au (km/s)^2.
    np.testing.assert_allclose(p.au*p.vt**2/1774,p.mass_floor,rtol=1e-9)
    assert round(scale*p.au)==1774
    print('minimum solar masses at zero and nominal clean delta',
          p.vt**2/scale,(p.vt**2+c['delta']**2)/scale)
    for mass in [2,3,4]:
        print('mass, max radial speed, max separation at equal RV (au)',
              mass,np.sqrt(mass*scale-p.vt**2),p.au*mass*scale/p.vt**2)


if __name__=='__main__':
    main()
