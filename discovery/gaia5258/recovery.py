"""Blind, fixed-window injection and recovery for TIC 463549712. No downloads."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import brentq

ROOT=Path(__file__).resolve().parent
SEED=52581422
REPEATS=1024


def visits():
    def read(name):
        return pd.read_csv(ROOT/name,dtype={'transit_id':str,'source_id':str})
    d=read('comparison.csv').merge(read('velocities.csv'),on='transit_id',validate='one_to_one')
    assert set(d.source_id)=={'5258142235029970816'} and len(d)==28
    assert np.allclose(d.observed,d.radial_velocity,equal_nan=True)
    clean=d.rv_validity_flag & (d.outlier_status==0) & ((d.radial_velocity_status & (3<<55))==0)
    assert np.array_equal(d.clean,clean) and clean.sum()==16
    times=read('timings.csv').query("type=='primary'")
    tess=1.606890580913759+np.polyfit(times.cycle,times.offset_days,1)[0]
    orbit=read('sb1.csv').iloc[0]
    assert np.isclose((((d.observed-d.SB1)/d.sigma)**2)[clean].sum(),orbit.obj_func_value)
    return d[clean].copy(),np.array([1/tess,1/orbit.period])


def basis(t,e,frequencies):
    # QR of the whitened Fourier design. First column is a floating mean.
    arg=frequencies[:,None]*(2*np.pi*t[None,:])
    X=np.stack([np.ones_like(arg),np.sin(arg),np.cos(arg),np.sin(2*arg),np.cos(2*arg)],axis=-1)
    q,r=np.linalg.qr(X/e[None,:,None])
    assert np.min(abs(np.diagonal(r,axis1=1,axis2=2)))>1e-10
    return q


def fixed(t,e,y,frequencies,harmonics):
    q=basis(t,e,frequencies)[:,:,:1+2*harmonics]
    coeff=np.einsum('fij,i->fj',q,y/e)
    fit=np.einsum('fij,fj->fi',q,coeff)*e
    return (((fit-y)/e)**2).sum(axis=1),fit


def blind(t,e,y,grid):
    # Inputs are row vectors. Each row is ranked by delta chi-square vs a constant.
    weighted=(y/e).T.copy(order='C')
    best=np.full((2,len(y)),-np.inf)
    freq=np.zeros_like(best)
    for j in range(0,len(grid),512):
        f=grid[j:j+512]
        q=basis(t,e,f)[:,:,1:].transpose(0,2,1).reshape(-1,len(t))
        scores=(q@weighted).reshape(len(f),4,-1)
        np.square(scores,out=scores)
        delta=scores[:,0]+scores[:,1]
        for h in range(2):
            if h:
                delta+=scores[:,2]+scores[:,3]
            win=delta.argmax(axis=0)
            val=delta[win,np.arange(len(y))]
            keep=val>best[h]
            best[h,keep]=val[keep]
            freq[h,keep]=f[win[keep]]
    return freq,best


def run():
    d,f0=visits()
    y=d.observed.to_numpy()
    t=d.obs_time_rv.to_numpy()
    t=t-t.min()
    e=d.sigma.to_numpy()
    window=1/np.ptp(t)
    grid=np.arange(1/30,2,window/10)
    assert np.min(abs(grid[:,None]-f0))>1e-12
    print('baseline, grid, periods',np.ptp(t),len(grid),1/f0)
    rng=np.random.default_rng(SEED)
    models={'TESS':d.TESS.to_numpy(),'SB1':d.SB1.to_numpy()}
    # Choose one common additive scatter from both candidate residual fits.
    scales=[]
    for name,pred in models.items():
        dof=len(y)-(2 if name=='TESS' else 6)
        scales.append(brentq(lambda s:np.sum((y-pred)**2/(e*e+s*s))-dof,0,200))
    print('diagnostic extra scatter km/s',scales)
    results=[]
    leverage=[]
    for jitter in [0.,max(scales)]:
        err=np.hypot(e,jitter)
        noise=rng.normal(size=(REPEATS,len(t)))*err
        curves=np.vstack([y,*models.values(),noise+models['TESS'],noise+models['SB1'],noise])
        wins,score=blind(t,err,curves,grid)
        for h in (1,2):
            peak=wins[h-1]
            # The second harmonic can represent a pure sine at twice its period.
            assert min(abs(k*peak[1]-f0[0]) for k in range(1,h+1))<window
            assert abs(peak[2]-f0[1])<window
            if h==2:
                pure=fixed(t,err,models['TESS'],f0[0]/np.array([1,2]),h)
                assert np.max(pure[0])<1e-15
            chi,fit=fixed(t,err,y,f0,h)
            baseline=np.sum(((y-np.average(y,weights=err**-2))/err)**2)
            check=fixed(t,err,y,peak[:1],h)[0][0]
            np.testing.assert_allclose(baseline-check,score[h-1,0],atol=1e-7)
            print('extra',round(jitter,2),'harmonics',h,'observed best days',round(1/peak[0],6),
                  'exact chi2',chi.round(2),'peak chi2',round(check,2))
            for k,name in enumerate(['TESS','SB1','constant']):
                select=slice(3+k*REPEATS,3+(k+1)*REPEATS)
                p=peak[select]
                nt,ns=(abs(p[:,None]-f0)<window).sum(axis=0)
                twice_t,twice_s=(abs(2*p[:,None]-f0)<window).sum(axis=0)
                results.append(dict(extra_kms=jitter,harmonics=h,model=name,trials=REPEATS,
                                    tess=nt,sb1=ns,tess_twice_period=twice_t,sb1_twice_period=twice_s,
                                    other=REPEATS-nt-ns-twice_t-twice_s,
                                    at_least_observed=int((score[h-1,select]>=score[h-1,0]).sum()),
                                    observed_best_days=1/peak[0],tess_chi2=chi[0],sb1_chi2=chi[1]))
            for i in range(len(t)):
                use=np.arange(len(t))!=i
                stats,_=fixed(t[use],err[use],y[use],f0,h)
                leverage.append(dict(extra_kms=jitter,harmonics=h,omitted=d.transit_id.iloc[i],
                                     tess_chi2=stats[0],sb1_chi2=stats[1],tess_better=stats[0]<stats[1]))
    a,b=pd.DataFrame(results),pd.DataFrame(leverage)
    print(a[['model','tess','sb1','tess_twice_period','sb1_twice_period','other','at_least_observed']].to_string(index=False))
    print(b.groupby(['extra_kms','harmonics']).tess_better.sum())
    a.to_csv(ROOT/'recovery.csv',index=False)
    b.to_csv(ROOT/'leverage.csv',index=False)


if __name__=='__main__':
    run()
