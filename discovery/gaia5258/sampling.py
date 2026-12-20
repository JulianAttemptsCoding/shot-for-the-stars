"""Can Gaia's sampling confuse the TESS eclipse clock with the published SB1?"""
import sys
import numpy as np
import pandas as pd
from pixels import ROOT, ID
from measure import P,T

sys.path.insert(0,str(ROOT.parent/'wide'))
import mass_epochs


def audit():
    path=ROOT/'velocities.csv'
    if not path.exists():
        mass_epochs.SOURCE=ID
        mass_epochs.DATA=path
        mass_epochs.extract()
    d=pd.read_csv(path,dtype={'source_id':str,'transit_id':str})
    o=pd.read_csv(ROOT/'sb1.csv',dtype={'source_id':str}).iloc[0]
    assert set(d.source_id)=={o.source_id}=={ID} and d.transit_id.is_unique
    assert o.grvs_mag>12 and o.astrometric_excess_noise==0
    good=d.rv_validity_flag.to_numpy() & (d.outlier_status.to_numpy()==0)
    train=good & ((d.radial_velocity_status.to_numpy() & (3<<55))==0)
    extra=good & ~train
    assert good.sum()==o.rv_n_obs_primary and train.sum()==o.rv_n_good_obs_primary
    rv=d.radial_velocity.to_numpy()
    err=d.radial_velocity_error.to_numpy()
    t=d.obs_time_rv.to_numpy()
    sb=mass_epochs.model(t-(o.ref_epoch-2010)*365.25,o.period,o.t_periastron,
                         np.radians(o.arg_periastron),o.eccentricity,
                         o.semi_amplitude_primary,o.center_of_mass_velocity)
    times=pd.read_csv(ROOT/'timings.csv')
    g=times[times.type=='primary']
    slope,base=np.polyfit(g.cycle,g.offset_days,1)
    # Gaia BJD-2455197.5 vs TESS BJD-2457000. Scale difference ignored here.
    phase=(t-1802.5-T-base)/(P+slope)
    design=np.column_stack([np.ones(len(t)),np.sin(2*np.pi*phase)])
    coeff=np.linalg.lstsq(design[train]/err[train,None],rv[train]/err[train],rcond=None)[0]
    sine=design@coeff
    print('TESS gamma and signed sine amplitude',coeff)
    for label,pred in [('SB1',sb),('TESS circular',sine)]:
        z=(rv-pred)/err
        chi=np.sum(z[train]**2)
        if label=='SB1':
            np.testing.assert_allclose(chi,o.obj_func_value,rtol=2e-5)
        print(label,'fit chi2',chi,'additional blended median abs error',
              np.median(abs(rv[extra]-pred[extra])),'km/s')
    print('extra prefer TESS',sum(abs(rv[extra]-sine[extra])<abs(rv[extra]-sb[extra])))
    for mask in [train,good]:
        w=err[mask]**-2
        w=w/w.sum()
        freq=1/(P+slope)
        print('n',mask.sum(),'sampling window modulus at difference and sum',
              [round(float(abs(w@np.exp(2j*np.pi*t[mask]*(freq+sign/o.period)))),4)
               for sign in (-1,1)])
    print('pixels',pd.read_csv(ROOT/'summary.csv').N.sum())
    pd.DataFrame(dict(transit_id=d.transit_id,valid=good,clean=train,phase=phase%1,
                      observed=rv,sigma=err,SB1=sb,TESS=sine)).to_csv(ROOT/'comparison.csv',index=False)


if __name__=='__main__':
    audit()
