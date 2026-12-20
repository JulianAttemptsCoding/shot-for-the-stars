"""Velocity prediction from timing. An independent observable, with shared Gaia epochs."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import brentq,minimize_scalar
from astropy.time import Time
from astropy.utils import iers

iers.conf.auto_download=False
HERE=Path(__file__).resolve().parent
rv=pd.read_csv(HERE/'gaia_rv.csv',dtype={'source_id':str,'transit_id':str})
assert len(rv)==27 and set(rv.source_id)=={'5228121577547916800'}
assert rv.rv_validity_flag.all() and rv.transit_id.is_unique
assert not rv.rv_assumed_sb2.any() and not rv.emission_lines.any()
strict=((rv.radial_velocity_status.to_numpy('int64')>>55)&3)==0
t=Time(rv.obs_time_rv.to_numpy()+2455197.5,format='jd',scale='tcb').tdb.jd-2457000
vel=rv.radial_velocity.to_numpy()
err=rv.radial_velocity_error.to_numpy()
# Days and days of delay. TESS + Gaia photometry only, computed before ASAS.
clocks={'frozen':(2227.3216273519884,.00200609571,-.00225077545)}
for row in pd.read_csv(HERE/'best.csv').query("model=='circular'").itertuples():
    clocks[row.test]=(row.setting,row.c2/1440,row.c3/1440)


def outer(clock,time):
    period,a,b=clock
    omega=2*np.pi/period
    delay=a*np.sin(omega*time)+b*np.cos(omega*time)
    deriv=omega*(a*np.cos(omega*time)-b*np.sin(omega*time))
    return delay,299792.458*deriv


def catalog():
    # Short Gaia DR4 SB1 orbit, relative to J2017.5 in TCB.
    m=2*np.pi*(rv.obs_time_rv.to_numpy()-2739.375-.9936913692151088)/2.4866821044903165
    ecc=.0084289370047591
    u=m.copy()
    for _ in range(6):
        u=m+ecc*np.sin(u)
    f=np.arctan2(np.sqrt(1-ecc**2)*np.sin(u),np.cos(u)-ecc)
    w=np.deg2rad(105.3121055244156)
    return -.9871239202999442+41.49889838473555*(np.cos(f+w)+ecc*np.cos(w))


def fit(name,keep,signal=vel,harm=2,jitter=0.,emit=False):
    tt=t[keep]
    weight=1/np.hypot(err[keep],jitter)
    y=signal[keep]
    delay,pred=outer(clocks[name],tt)
    # Include the shift of the inner orbital phase, and the velocity of
    # the entire pair. Scale zero removes both. Refit period for each scale.
    def profile(factor,details=False):
        phase=tt-1000.-factor*delay
        data=y-factor*pred
        def cost(dp,detail=False):
            angle=2*np.pi*phase/(2.4867+dp*1.e-4)
            terms=[np.ones_like(tt)]
            for i in range(1,harm+1):
                terms.extend((np.sin(i*angle),np.cos(i*angle)))
            design=np.stack(terms,axis=1)
            beta=np.linalg.lstsq(design*weight[:,None],data*weight,rcond=None)[0]
            residual=data-design@beta
            return (residual,beta) if detail else np.sum((weight*residual)**2)
        sol=minimize_scalar(cost,method='bounded',bounds=(-6.,6.),options={'xatol':1.e-7})
        assert sol.success and abs(sol.x)<5.99
        return cost(sol.x,True) if details else sol.fun
    opt=minimize_scalar(profile,method='bounded',bounds=(-5.,5.))
    assert opt.success and abs(opt.x)<4.95
    if emit:
        residual,beta=profile(1,True)
        pd.DataFrame(dict(btjd=tt,velocity=y,error=err[keep],predicted_extra=pred,
                          residual0=profile(0,True)[0],residual1=residual,
                          clean=strict[keep])).to_csv(HERE/'velocity_residuals.csv',index=False)
    def delta(k):
        return profile(k)-opt.fun-1
    return dict(clock=name,n=len(y),harmonics=harm,jitter=jitter,null=profile(0.),
                fixed=profile(1.),free=opt.fun,scale=opt.x,
                low=brentq(delta,-7.,opt.x),high=brentq(delta,opt.x,7.))


def main():
    check=np.sum(((vel-catalog())/err)**2)
    assert abs(check-24.7453)<.001 and strict.sum()==20
    allpts=np.ones(len(t),bool)
    clock=clocks['frozen']
    delay,speed=outer(clock,t)
    approx=(outer(clock,t+.01)[0]-outer(clock,t-.01)[0])*299792.458/.02
    np.testing.assert_allclose(speed,approx,atol=1.e-7)
    print("catalog chi2",check,"predicted range",speed.min(),speed.max())
    rows=[fit(key,allpts,emit=key=='frozen') for key in clocks]
    rows.extend([fit('frozen',strict),fit('frozen',allpts,harm=1),
                 fit('frozen',allpts,jitter=2.)])
    table=pd.DataFrame(rows)
    table.to_csv(HERE/'velocity_test.csv',index=False)
    print(table.round(3).to_string(index=False))
    # Recovery control at the actual dates including the propagated time delay.
    for k in (0.,1.,-1.):
        y=-2+41*np.sin((t-k*delay)*2*np.pi/2.4867+.1)+k*speed
        assert abs(fit('frozen',allpts,y)['scale']-k)<.0001
    leave=[]
    for i in range(len(t)):
        f=fit('frozen',np.arange(len(t))!=i)
        leave.append((f['scale'],f['null']-f['fixed']))
    print("omitting one visit, scale and improvement",np.round(np.array(leave).min(axis=0),3),
          np.round(np.array(leave).max(axis=0),3))


if __name__=='__main__':
    main()
