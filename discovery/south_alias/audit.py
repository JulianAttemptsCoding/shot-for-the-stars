"""Cross-check local recovery counts, data influence and robustness to heavy tails."""
from fit import *
from scipy.optimize import minimize

def audit():
    chunks=[]
    for path in sorted((HERE/'trials').glob('batch*.csv')):
        df=pd.read_csv(path)
        assert np.isfinite(df[['score1','score5','p1','p5','delta']]).all().all()
        np.testing.assert_allclose(df.delta,df.score1-df.score5,atol=1e-8)
        assert all(df.p1.between(1.602,1.606)) and all(df.p5.between(5.27,5.30))
        chunks.append(df)
    data=pd.concat(chunks)
    assert len(chunks)==66 and len(data)==33280
    assert not data.duplicated(['part','jitter','trial','source']).any()
    assert data.groupby(['part','jitter','trial']).source.nunique().eq(2).all()
    reference=pd.read_csv(HERE/'calibration.csv')
    results=[]
    for (jitter,source),r in data.groupby(['jitter','source']):
        assert len(r)==(8448 if jitter==15 else 8192)
        sign=1 if source=='5d' else -1
        err=sign*r.delta<0
        q=reference[(reference.source==source)&(reference.jitter==jitter)&(reference.event=='wrong local winner')].iloc[0]
        assert err.sum()==q['count']
        floor=np.hypot(sig[good],jitter)
        a,b=[fit(t[good],v[good],floor,f,starts=4) for f in freq]
        assert abs(b[1]-a[1]-q.delta)<1e-5
        # Sample the least decisive recovery and the one most strongly wrong.
        for j in [r.iloc[abs(r.delta).values.argmin()],r.iloc[(sign*r.delta).values.argmin()]]:
            rng=np.random.default_rng([282168160,int(j.part),int(1000*jitter)])
            noise=rng.standard_normal((int(j.trial)+1,good.sum()))[-1]
            y=predict(t[good],*(a if source=='5d' else b)[0])+floor*noise
            p=[fit(t[good],y,floor,f,starts=12)[1] for f in freq]
            results.append(dict(source=source,jitter=jitter,part=j.part,trial=j.trial,original=j.delta,recheck=p[1]-p[0]))
    result=pd.DataFrame(results)
    result.to_csv(HERE/'rescore.csv',index=False)
    print('trials OK, targeted re-fit reversals',sum(result.original*result.recheck<0),'of',len(result))

def robust():
    # Compute each trial from its waveform, reweighting individual velocities
    # via heavy-tail likelihood instead of manually removing the largest error.
    rows=[]
    clean_v=v[good]
    clean_t=t[good]
    saved=pd.read_csv(HERE/'solutions.csv')
    for nu in [2,4,8,1000000]:
        for p0,name in zip(freq,['5d','1d6']):
            def objective(z):
                q,e,ph,g,x,y,extra=z
                err=clean_v-predict(clean_t,p0+q/baseline,e,ph,g,x,y)
                var=sig[good]**2+extra**2
                return float(np.sum(np.log(var)+(nu+1)*np.log1p(err**2/(var*nu))))
            seeds=[]
            for r in saved[(saved.clock==name)&(saved['sample']!='include_flagged')].itertuples():
                for phase in [r.phase,r.phase+1.6,r.phase-1.6]:
                    z=[(1/r.P-p0)*baseline,r.e,phase,r.gamma,r.X,r.Y,12.]
                    bounds=[(-.48,.48),(0,.85),(-35,35),(-200,200),(-250,250),(-250,250),(.001,100)]
                    seeds.append(minimize(objective,z,method='L-BFGS-B',bounds=bounds,
                                          options={'ftol':1.e-11,'maxiter':500}))
            best=min(seeds,key=lambda s:s.fun)
            assert np.isfinite(best.fun)
            q,e,phase,g,x,y,extra=best.x
            rows.append(dict(nu=nu,clock=name,score=best.fun,scatter=extra,period=1/(p0+q/baseline),
                             e=e,K=np.hypot(x,y),gamma=g,success=best.success))
    sheet=pd.DataFrame(rows)
    sheet.to_csv(HERE/'robust.csv',index=False)
    print(sheet.round(4).to_string(index=False))
if __name__=='__main__':
    audit()
    robust()
