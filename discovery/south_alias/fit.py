"""Two competing period neighborhoods at the actual public Gaia visits."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from astropy.timeseries import LombScargle

HERE=Path(__file__).resolve().parent
RAW=HERE.parent/'sky_followup'/'raw'
ID='5786356760685928704'
df=pd.read_csv(RAW/'rv7.csv',dtype={'source_id':str})
o=pd.read_csv(RAW/'orbits.csv',dtype={'source_id':str}).set_index('source_id').loc[ID]
assert set(df.source_id)=={ID}
keep=(df.rv_validity_flag & (df.outlier_status==0)).values
flags=(df.radial_velocity_status.to_numpy()&(3<<55))!=0
good=keep&~flags
t=df.obs_time_rv.values-2739.375
v=df.radial_velocity.values
sig=df.radial_velocity_error.values
freq=[1/o.period,1/1.60385]
tau=2*np.pi
baseline=np.ptp(t[good])
def xy(t,f,e,phase):
    M=tau*t*f+phase
    E=M+e*np.sin(M)
    for _ in range(9):
        E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    assert np.max(abs(E-e*np.sin(E)-M))<1.e-8
    return (np.cos(E)-e)/(1-e*np.cos(E))+e,np.sqrt(1-e*e)*np.sin(E)/(1-e*np.cos(E))

def predict(t,f,e,phase,gamma,X,Y):
    a,b=xy(t,f,e,phase)
    return gamma+X*a+Y*b

def catalog(t):
    w=np.deg2rad(o.arg_periastron)
    return predict(t,freq[0],o.eccentricity,-tau*o.t_periastron*freq[0],o.center_of_mass_velocity,
                   o.semi_amplitude_primary*np.cos(w),-o.semi_amplitude_primary*np.sin(w))

def fit(t0,y,s,f0,circular=False,starts=4):
    def profile(theta,detail=False):
        q=theta[0]
        e,ph=(0.,0.) if circular else theta[1:]
        f=f0+q/baseline
        a,b=xy(t0,f,e,ph)
        D=np.column_stack((np.ones_like(a),a,b))/s[:,None]
        coef=np.linalg.lstsq(D,y/s,rcond=None)[0]
        err=D@coef-y/s
        return [f,e,ph,*coef] if detail else err
    if circular:
        choices=[([q],([-0.48],[0.48])) for q in (-.24,0,.24)]
    else:
        choices=[([q,e,ph],([-.48,0,-20],[.48,.85,20])) for q,e in [(0,.2),(-.18,.55),(.18,.55)]
                 for ph in np.arange(starts)*tau/starts]
    fits=[least_squares(profile,x,bounds=b,max_nfev=85,ftol=1e-9) for x,b in choices]
    best=min(fits,key=lambda z:z.cost)
    return profile(best.x,True),best.cost*2

def main():
    cat=np.sum(((catalog(t[good])-v[good])/sig[good])**2)
    print('catalog',cat,'advertised',o.obj_func_value)
    assert good.sum()==19 and np.isclose(cat,o.obj_func_value,rtol=.001)
    rows=[]
    folds=[]
    for name,m,jitter in [('clean',good,0),('floor15',good,15),('include_flagged',keep,0),
                          ('clean_minus_first',good&(t>t[good].min()),0)]:
        s=np.hypot(sig,jitter)
        for label,f0 in zip(['5d','1d6'],freq):
            for circular in [True,False]:
                params,cost=fit(t[m],v[m],s[m],f0,circular,8)
                a,e,p,g,x,y=params
                pred=predict(t,*params)
                resid=(pred-v)/s
                assert np.isclose((resid[m]**2).sum(),cost)
                rows.append(dict(sample=name,n=sum(m),clock=label,circular=circular,P=1/a,e=e,K=np.hypot(x,y),
                                 gamma=g,phase=p,X=x,Y=y,chi2=cost,worst=np.max(abs(resid[m])),
                                 flagged_mae=np.mean(abs(pred[keep&flags]-v[keep&flags]))))
                if name=='clean':
                    dt=t[good]
                    groups=np.cumsum(np.r_[0,np.diff(dt)>2])
                    for i in np.unique(groups):
                        train=good.copy()
                        train[good]=groups!=i
                        test=good&~train
                        h,loss=fit(t[train],v[train],s[train],f0,circular)
                        for j in np.where(test)[0]:
                            folds.append(dict(clock=label,circular=circular,block=i,index=j,
                                  observed=v[j],sigma=s[j],held_prediction=predict(t[j:j+1],*h)[0],train_loss=loss))
    results=pd.DataFrame(rows)
    results.to_csv(HERE/'solutions.csv',index=False)
    print(results[['sample','clock','circular','P','e','K','gamma','chi2','flagged_mae']].round(3).to_string(index=False))
    b=pd.DataFrame(folds)
    b['absolute_error']=abs(b.observed-b.held_prediction)
    b.to_csv(HERE/'held.csv',index=False)
    print(b.groupby(['clock','circular']).absolute_error.agg(['mean','median','max']).round(2))
    print('blocks',len(set(b.block)))
if __name__=='__main__':main()
