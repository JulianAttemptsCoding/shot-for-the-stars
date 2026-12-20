"""TESS follow-up: location and coherence tests with sector-preserving controls."""
import os
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[k]='1'
import numpy as np,pandas as pd
from astropy.timeseries import LombScargle,BoxLeastSquares
from photometry_data import HERE,ASSETS,sectors

def extract(i,sec,side):
    with np.load(ASSETS/f'bin{i}_{sec}.npz') as d:
        t,y,pos,z=(d[k] for k in ['t','y','pos','nuis'])
    yy,xx=np.mgrid[:11,:11]
    # Orthogonalize compact trial profiles to reduce light from the other star.
    a=np.stack([np.exp(-.5*((xx-x)**2+(yy-b)**2)/.85**2).ravel() for x,b in pos])
    if np.linalg.norm(pos[0]-pos[1])>=1.5:
        wt=np.linalg.pinv(a)[:,side]
    else:wt=a[side]
    flux=y@wt
    v=flux-z@np.linalg.lstsq(z,flux,rcond=None)[0]
    v-=np.median(v)
    sig=np.median(abs(v))*1.4826
    return t,np.clip(v/sig,-10,10),pos

def quick():
    s=pd.read_csv(HERE/'prior_screen.csv')
    rows=[]
    for i in [15,12,28,0,13]:
        row=next(s[s.row==i].itertuples())
        for sec in sectors(row):
            for side,p in enumerate([row.p1,row.p2]):
                t,y,pos=extract(i,sec,side)
                f=np.arange(1/12,3,1/(40*np.ptp(t)))
                ls=LombScargle(t,y)
                power=ls.power(f)
                best=f[np.argmax(power)]
                delta=min(abs(best-h/p) for h in (1,2))
                rows.append(dict(row=i,side=side+1,sector=sec,expected=p,peak=1/best,cycles_off=delta*np.ptp(t),
                       own=float(ls.power(1/p)),harmonic=float(ls.power(2/p)),top=float(ls.power(best))))
    df=pd.DataFrame(rows)
    df.to_csv(ASSETS/'period_free.csv',index=False)
    print(df[df.row==15].round(3).to_string(index=False))

def coherence(i,side,draws=2047):
    s=pd.read_csv(HERE/'prior_screen.csv',dtype={'source1':str,'source2':str})
    row=next(s[s.row==i].itertuples())
    from gaia_export import get
    star=get().set_index('source_id').loc[[row.source1,row.source2][side]]
    p,err=star.period,star.period_error
    pieces=[extract(i,sec,side)[:2] for sec in sectors(row)]
    t=np.concatenate([v[0] for v in pieces])
    flux=np.concatenate([v[1] for v in pieces])
    label=np.concatenate([np.full(len(v[0]),j) for j,v in enumerate(pieces)])
    # Fit a periodic box within three formal period errors. Optimize transit epoch
    # and duration identically for real times and independently phase-shifted sectors.
    dur=np.array([.06,.09,.13,.19,.26]) if p>1 else np.array([.04,.06,.09])
    n=max(41,int(np.ceil(6*err*np.ptp(t)/p/(dur.min()/7)))+1)
    periods=np.linspace(p-3*err,p+3*err,n)
    rng=np.random.default_rng(610000+i*2+side)
    def peak(offsets):
        trial=t+offsets[label]
        ind=np.argsort(trial)
        model=BoxLeastSquares(trial[ind],flux[ind])
        r=model.power(periods,dur,objective='likelihood',oversample=8)
        j=int(np.argmax(r.power))
        return r.power[j],r.period[j],r.duration[j],r.transit_time[j],r.depth[j]
    base=peak(np.zeros(len(pieces)))
    null=np.empty(draws)
    for k in range(draws):
        null[k]=peak(rng.uniform(0,p,len(pieces)))[0]
    return dict(row=i,side=side+1,P=p,grid=n,best_period=base[1],duration=base[2],epoch=base[3],depth_scaled=base[4],
            gain=base[0],beats=int((null>=base[0]).sum()),total=draws,
            fraction=(1+int((null>=base[0]).sum()))/(draws+1),null99=np.quantile(null,.99))

if __name__=='__main__':
    import sys
    if '--long' in sys.argv:
        for i in (15,12,28,0,13):
            for side in range(2):
                path=ASSETS/f'coherence_{i}_{side+1}.csv'
                if path.exists():continue
                result=coherence(i,side)
                pd.DataFrame([result]).to_csv(path,index=False)
                print(i,side,result['fraction'],flush=True)
    else:quick()
