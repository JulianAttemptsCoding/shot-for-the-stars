"""Challenge each published solution on its own public Gaia epoch velocities."""
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
import pandas as pd
from astropy.timeseries import LombScargle
from gaia_export import ROOT,get

ROWS=[12,28,15]
def uses(df):
    return df.rv_validity_flag & ~df.rv_assumed_sb2 & df.radial_velocity.notna() & (df.radial_velocity_error>0)

def design(t,p):
    ph=t*(2*np.pi/p)
    return np.column_stack([np.ones(len(t)),np.cos(ph),np.sin(ph),np.cos(2*ph),np.sin(2*ph)])

def linear(x,y,dy):
    coeff=np.linalg.lstsq(x/dy[:,None],y/dy,rcond=1e-12)[0]
    return coeff,float(np.sum(((y-x@coeff)/dy)**2))

def fit_clock(t,y,dy,p):
    # Epoch zero chosen at the weighted mean for numerical stability.
    t=t-np.average(t,weights=dy**-2)
    coeff,ss=linear(design(t,p),y,dy)
    g,c,s=coeff[:3]
    ph=np.arctan2(-s,c)
    def model(a):
        f,g,k,e,angle,phase=a
        mean=2*np.pi*t*f+phase
        E=mean.copy()
        for _ in range(12):
            E-=(E-e*np.sin(E)-mean)/(1-e*np.cos(E))
        nu=np.arctan2(np.sqrt(1-e*e)*np.sin(E),np.cos(E)-e)
        return g+k*(np.cos(nu+angle)+e*np.cos(angle))
    df=.5/np.ptp(t)
    trials=[least_squares(lambda a:(model(a)-y)/dy,
              [1/p,g,np.hypot(c,s),.10,angle,ph-angle],
              bounds=([1/p-df,-2000,0,0,-20,-30],[1/p+df,2000,1000,.8,20,30]),
              x_scale='jac',max_nfev=500)
            for angle in np.linspace(-np.pi,np.pi,5,endpoint=False)]
    best=min(trials,key=lambda x:x.cost)
    assert best.success
    f,sys,k,e=best.x[:4]
    dof=len(t)-6
    sc=max(1,2*best.cost/dof)
    unc=np.sqrt(sc*np.diag(np.linalg.pinv(best.jac.T@best.jac,rcond=1e-15)))
    return dict(new_period=1/f,new_period_err=unc[0]/f**2,gamma=sys,gamma_err=unc[1],semi=k,ecc=e,
                chi2_red=2*best.cost/dof,mf=1.036149e-7*k**3*(1-e*e)**1.5/f)

def blind(t,y,dy):
    freq=np.arange(1/1200,4,1/(12*np.ptp(t)))
    model=LombScargle(t,y,dy)
    powr=model.power(freq,method='fast',method_kwds={'trig_sum_kwds':{'oversampling':8}})
    k=int(np.nanargmax(powr))
    outside=np.abs(freq-freq[k])>1.5/np.ptp(t)
    ix=int(np.nanargmax(np.where(outside,powr,np.nan)))
    return 1/freq[k],float(model.power(freq[k])),1/freq[ix],float(model.power(freq[ix]))

def groups(t):
    return np.cumsum(np.r_[True,np.diff(t)>1.])

def challenge(tab,own,other):
    x=tab[uses(tab)].sort_values('obs_time_rv')
    t=x.obs_time_rv.to_numpy(float)
    y=x.radial_velocity.to_numpy(float)
    err=x.radial_velocity_error.to_numpy(float)
    p=own.period
    q=other.period
    times=groups(t)
    freq0=1/p
    base=design(t,p)
    rival=design(t,q)
    constant=np.ones((len(t),1))
    null=linear(constant,y,err)[1]
    raw=linear(base,y,err)[1]
    leakage=linear(rival,y,err)[1]
    chis=np.zeros(3)
    kept=0
    for g in np.unique(times):
        test=times==g
        train=~test
        for k,m in enumerate([constant,base,rival]):
            w=linear(m[train],y[train],err[train])[0]
            chis[k]+=np.sum(((y[test]-m[test]@w)/err[test])**2)
        pp,_,_,_=blind(t[train],y[train],err[train])
        kept+=int(abs(1/pp-freq0)<1.5/np.ptp(t[train]))
    b,pow1,b2,pow2=blind(t,y,err)
    # Collapse to one weighted epoch per group to limit leverage of repeated visits.
    tr,yr,er=np.array([(np.average(t[times==g],weights=err[times==g]**-2),
                         np.average(y[times==g],weights=err[times==g]**-2),
                         1/np.sqrt(np.sum(err[times==g]**-2))) for g in np.unique(times)]).T
    compact=blind(tr,yr,er)[0]
    clean=x.outlier_status.to_numpy()==0
    noflag=blind(t[clean],y[clean],err[clean])[0]
    orbit=fit_clock(t,y,err,p)
    return dict(n=len(x),groups=len(tr),catalog=p,partner=q,peak_period=b,peak_power=pow1,
        alt_period=b2,alt_power=pow2,days_only=compact,flags_removed=noflag,safe_drops=kept,
        train_R2=1-raw/null,partner_R2=1-leakage/null,
        predicted_R2=1-chis[1]/chis[0],partner_predicted_R2=1-chis[2]/chis[0],**orbit)

def limits(p,left,right,f1,f2):
    dp=np.hypot(left.pmra-right.pmra,left.pmdec-right.pmdec)
    vt=4.74047*dp/p.plx
    gamma=abs(f1['gamma']-f2['gamma'])
    var=np.hypot(f1['gamma_err'],f2['gamma_err'])
    projected=p.au*vt**2/1774.26
    mass=p.au*(vt**2+gamma**2)/1774.26
    return dict(row=int(p.row),au=p.au,transverse=vt,delta_gamma=gamma,uncertainty=var,
                transverse_mass=projected,refit_mass=mass,**{f'max_dgamma_M{m}': np.sqrt(max(1774.26*m/p.au-vt**2,0)) for m in [3,4,6,8]})

def main():
    inp=pd.read_csv(ROOT/'prior_screen.csv',dtype={'source1':str,'source2':str})
    targets=get().set_index('source_id')
    rows=[]
    pairs=[]
    for i in ROWS:
        s=inp.iloc[i]
        tab=pd.read_csv(ROOT/'epochs'/f'p{i:02d}.csv',dtype={'source_id':str})
        objs=[s.source1,s.source2]
        fit=[]
        for k,star in enumerate(objs):
            r=challenge(tab[tab.source_id==star],targets.loc[star],targets.loc[objs[1-k]])
            fit.append(r)
            rows.append(dict(row=i,star=star,**r))
            print(i,star,round(r['peak_period'],6),r['safe_drops'],r['groups'],flush=True)
        pairs.append(limits(s,targets.loc[objs[0]],targets.loc[objs[1]],*fit))
    pd.DataFrame(rows).to_csv(ROOT/'period_challenge.csv',index=False)
    pd.DataFrame(pairs).to_csv(ROOT/'velocity_challenge.csv',index=False)

if __name__=='__main__':
    main()
