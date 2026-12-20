"""Paired local orbit recovery at the actual 19 unblended visits.

The two neighborhoods are fixed in advance here, although selected using
the observations. This is not a blind false-alarm probability.
"""
import argparse, os, time
for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[var]='1'
from fit import np, pd, HERE, good, t, v, sig, fit, freq, predict
from scipy.stats import binomtest

def simulate(rep,part,jitter,starts):
    t0,y=t[good],v[good]
    noise=np.hypot(sig[good],jitter)
    fits=[fit(t0,y,noise,f,starts=starts) for f in freq]
    means=[predict(t0,*p) for p,x in fits]
    diff=fits[1][1]-fits[0][1]
    rng=np.random.default_rng([282168160,part,int(jitter*1000)])
    rows=[]
    since=time.monotonic()
    for i in range(rep):
        z=rng.standard_normal(len(t0))
        for label,mu in zip(['5d','1d6'],means):
            trial=mu+z*noise
            (p,a),(q,b)=[fit(t0,trial,noise,f,starts=starts) for f in freq]
            rows.append((part,i,label,jitter,starts,diff,b-a,a,b,p[1],q[1],1/p[0],1/q[0]))
        if (i+1)%128==0:
            print('pairs',i+1,'elapsed',round(time.monotonic()-since,2),flush=True)
    return pd.DataFrame(rows,columns='part trial source jitter starts measured delta score5 score1 e5 e1 p5 p1'.split())

def summarize():
    chunks=[pd.read_csv(f) for f in sorted((HERE/'trials').glob('batch*.csv'))]
    data=pd.concat(chunks)
    assert not data.duplicated(['part','trial','jitter','source']).any()
    summary=[]
    for (source,jitter,starts),d in data.groupby(['source','jitter','starts']):
        obs=d.measured.iloc[0]
        assert np.ptp(d.measured)<1.e-6
        for label,hit in [('wrong local winner',d.delta<0 if source=='5d' else d.delta>0),
                          ('as far toward rival as observed',d.delta<=obs if source=='5d' else d.delta>=obs),
                          ('both fits as poor as data',d[['score5','score1']].min(axis=1)>=(125.8758307 if jitter==0 else 25.177) if jitter in (0,15) else np.zeros(len(d),bool))]:
            if label.startswith('both') and jitter not in (0,15):continue
            k=int(hit.sum())
            ci=binomtest(k,len(hit)).proportion_ci(method='wilson')
            summary.append(dict(source=source,jitter=jitter,starts=starts,n=len(hit),event=label,
                                count=k,rate=k/len(hit),low=ci.low,high=ci.high,delta=obs))
    out=pd.DataFrame(summary)
    out.to_csv(HERE/'calibration.csv',index=False)
    print(out.round(4).to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--pairs',type=int,default=0)
    p.add_argument('--part',type=int,default=0)
    p.add_argument('--noise',type=float,default=15.)
    p.add_argument('--starts',type=int,default=4)
    arg=p.parse_args()
    if arg.pairs:
        target=HERE/'trials'/f'batch-{arg.part:03d}-{arg.noise:g}.csv'
        target.parent.mkdir(exist_ok=True)
        if target.exists():raise ValueError('Use a distinct part or remove a redundant copy first')
        a=simulate(arg.pairs,arg.part,arg.noise,arg.starts)
        a.to_csv(target,index=False)
    summarize()
