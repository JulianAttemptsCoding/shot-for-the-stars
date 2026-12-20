"""Independent reanalysis in minutes. Run from the historical directory or its packet."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize

ROOT=Path(__file__).resolve().parent
OLDER=ROOT if (ROOT/'primary_times.csv').exists() else ROOT.parents[2]/'eclipses/third-body'
T=pd.read_csv(OLDER/'primary_times.csv').query("source=='cut'")
G=pd.read_csv(OLDER/'gaia_offsets.csv').query("not edge")
D=pd.read_csv(ROOT/'tested.csv')
assert len(T)==63 and len(G)==2 and len(D)==783
P=2.486734591567
EPOCH=1599.228596533
ref=lambda n:EPOCH+P*n
N=np.r_[T.cycle,np.rint(G.cycle)]
OC=np.r_[1440*(T.t-ref(T.cycle)),G.offset_min]
ERR=np.r_[1440*T.err,(G.hi_min-G.lo_min)/2]
assert np.max(abs(ref(D.cycle)-D.linear))<1.e-7
night,idx,rep=np.unique(D.HJD.astype(int),return_inverse=True,return_counts=True)
nn=len(night)
index=D.cycle.to_numpy()
dt=(D.btjd.to_numpy()-ref(index))*1440
obs=D.MAG_0.to_numpy().copy()
original={name:1440*(D[name].to_numpy()-ref(index)) for name in ['linear','quadratic','circular']}


def profile(x,width=90):
    # Cosine bell with full duration three hours. Independent of the TESS template.
    a=np.pi*np.clip(x/width,-1.,1.)
    return (1+np.cos(a))/2.,-np.pi*np.sin(a)/(2*width)


def frozen():
    # Per-field median contrast with identical night resampling in each comparison.
    results=[]
    for subset in ['all',*sorted(D.field.unique()),'early','late']:
        use=np.ones(len(D),bool)
        if subset in set(D.field):
            use=(D.field==subset).to_numpy()
        if subset in ('early','late'):
            use=(D.HJD.to_numpy()<D.HJD.median())==(subset=='early')
        for model,prediction in original.items():
            x=abs(dt-prediction)
            in_core=use&(x<=30)
            baseline=use&np.logical_and.reduce([abs(dt-v)>110 for v in original.values()])
            y=obs.copy()
            for field in D.field.unique():
                f=(D.field==field).to_numpy()
                if np.any(f&baseline):
                    y[f]-=np.median(obs[f&baseline])
            results.append(dict(group=subset,model=model,core=in_core.sum(),
                   nights=len(set(idx[in_core])),median=np.median(y[in_core])))
    df=pd.DataFrame(results)
    df.to_csv(ROOT/'core.csv',index=False)
    print("30 min half-window medians")
    print(df.pivot(index='group',columns='model',values='median').round(4).to_string())
    rng=np.random.default_rng(454543162)
    w=np.bincount(idx)[idx]**-1.
    # Unequal repeat counts per day. Resample whole days with replacement,
    # preserving field identity. Profile depth after demeaning by field.
    boot=np.zeros((4096,3))
    for k in range(0,len(boot),128):
        draw=rng.integers(nn,size=(128,nn))
        bins=np.array([np.bincount(row,minlength=nn) for row in draw])
        weights=bins[:,idx]*w
        for j,model in enumerate(original):
            x=profile(dt-original[model])[0]
            cross,ss=0.,0.
            for name in D.field.unique():
                mask=(D.field==name).to_numpy()
                wf=weights[:,mask]
                a=x[mask]
                b=obs[mask]
                total=wf.sum(axis=1)
                cross+=wf@(a*b)-(wf@a)*(wf@b)/total
                ss+=wf@(a*a)-(wf@a)**2/total
            boot[k:k+128,j]=np.maximum(0,cross)/np.sqrt(ss)
    print("paired day bootstrap circular exceeds linear, quadratic",
          (boot[:,2,None]>boot[:,:2]).sum(axis=0).tolist(),"of",len(boot))


def columns(n,kind,value):
    a=[np.ones_like(n),n/600]
    if kind=='quadratic':
        a.append((n/600)**2)
    if kind=='ramp':
        # Constant period in the distant past. Quadratic O-C after change.
        a.append((np.maximum(n-value,0.)/600)**2)
    if kind=='jump':
        a.append(np.maximum(n-value,0.)/600)
    if kind=='circular':
        arg=2*np.pi*ref(n)/value
        a.extend((np.sin(arg),np.cos(arg)))
    return np.stack(a,axis=1)


def fit_models(tag,floor,scatter,yearly=False,width=90):
    # Correlated TESS timing zero points within each two-sector season.
    C=np.diag(ERR**2)
    for first in (11,37,64):
        h=np.r_[T.sector.isin([first,first+1]).astype(float),0.,0.]
        C+=floor**2*np.outer(h,h)
    C[-2:,-2:]+=np.eye(2)*floor**2
    W=np.linalg.inv(np.linalg.cholesky(C))
    rows=[]
    groups=D.field if not yearly else D.field+(D.HJD//365.25).astype(int).astype(str)
    ids=pd.factorize(groups)[0]
    weights=1./rep[idx]
    sumw=np.bincount(ids,weights=weights)
    def center(y):
        return y-(np.bincount(ids,weights=y*weights)/sumw)[ids]
    centered=center(obs)
    wy=centered*weights/scatter**2
    def fit(kind,val,refine=False):
        X=W@columns(N,kind,val)
        A=columns(index,kind,val)
        Q,R=np.linalg.qr(X)
        if np.linalg.cond(R)>1.e8:
            return
        coef=np.linalg.solve(R,Q.T@(W@OC))
        train=np.linalg.norm(X@coef-W@OC)**2
        U=A@np.linalg.inv(R)
        dt0=dt-A@coef
        def cost(z,report=False):
            raw,deriv=profile(dt0-U@z,width)
            x=center(raw)
            wx=weights*x/scatter**2
            dep=max(0.,(wy@x)/max(1.e-12,x@wx))
            gain=dep*(wy@x)
            total=train+z@z-gain
            if report:
                return total,train+z@z,gain,dep,float(np.max(abs(A@coef+U@z)))
            grad=2*z+2*dep*(U.T@(deriv*(wy-wx*dep)))
            return total,grad
        null=np.zeros(X.shape[1])
        best=cost(null,True)
        bestvec=null
        # Refine the timing-only fit. Retry a small symmetric set of starts
        # along the direction with greatest leverage on the ASAS timings.
        direction=np.mean(U,axis=0)
        direction/=max(1.e-12,np.linalg.norm(direction))
        starts=[0,-2,2] if kind!='circular' or train<200 else [0]
        if kind in ('linear','quadratic'):
            # Broader search in case a constraint leaves the local gradient
            # exactly zero near the timing-only ephemeris.
            starts=np.arange(-12.,12.001,.5)
            pt=np.arange(1.,len(null)+1)*.17
            for k in range(len(null)):
                eps=np.eye(len(null))[k]*1.e-5
                diff=(cost(pt+eps)[0]-cost(pt-eps)[0])/2.e-5
                assert abs(diff-cost(pt)[1][k])<.001
        elif refine:
            starts=[-4,-2,-1,0,1,2,4]
        for pos in starts:
            sol=minimize(cost,null+pos*direction,jac=True,method='BFGS',
                         options={'gtol':1.e-5,'maxiter':60})
            if np.isfinite(sol.fun) and sol.fun<best[0] and np.linalg.norm(sol.jac)<.01:
                best=cost(sol.x,True)
                bestvec=sol.x.copy()
        # Do not use extrapolations into the common secondary exclusion.
        if best[-1]+width>=.88*1440:
            return
        coeff=coef+np.linalg.solve(R,bestvec)
        timings=columns(N,kind,val)@coeff
        signal=profile(dt-A@coeff,width)[0]
        after=center(obs-best[3]*signal)
        valcheck=np.linalg.norm(W@(timings-OC))**2+np.dot(weights,(after**2-centered**2))/scatter**2
        assert abs(valcheck-best[0])<1.e-4
        rows.append(dict(test=tag,model=kind,setting=val,loss=best[0],
                         train=best[1],gain=best[2],depth=best[3],
                         maxoffset=best[4],train_only=train,
                         **{f'c{i}':x for i,x in enumerate(coeff)}))
    fit('linear',0)
    fit('quadratic',0)
    for k in list(range(-1500,510,25)):
        fit('ramp',k)
    for k in range(-300,510,20):
        fit('jump',k)
    for period in np.unique(np.r_[1/np.arange(1/40000,1/300,1/120000),2227.3216273519884]):
        fit('circular',period)
    coarse=pd.DataFrame(rows)
    for kind,h in [('ramp',25),('jump',20),('circular',0)]:
        group=coarse[coarse.model==kind]
        best=group.loc[group.loss.idxmin(),'setting']
        for k in np.arange(-10,11):
            val=best+k*h/10 if h else 1/(1/best+k/1200000)
            fit(kind,val,True)
    out=pd.DataFrame(rows).sort_values('loss').drop_duplicates(['test','model','setting'])
    best=out.loc[out.groupby('model').loss.idxmin()]
    print(tag,best[['model','setting','loss','train','gain','depth']].round(3).to_string(index=False))
    return out


def main():
    frozen()
    fits=[fit_models('formal',0.,.045),fit_models('season',.5,.060,True),
          fit_models('wide',1.,.060,True,105)]
    allfits=pd.concat(fits,ignore_index=True)
    allfits.to_csv(ROOT/'recheck.csv',index=False)
    best=allfits.loc[allfits.groupby(['test','model']).loss.idxmin()]
    best.to_csv(ROOT/'best.csv',index=False)


if __name__=='__main__':
    main()
