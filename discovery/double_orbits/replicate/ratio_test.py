"""Pairing randomization: all systems are candidates, no resonance inference."""
import numpy as np
import pandas as pd
from pathlib import Path
HERE=Path(__file__).resolve().parent
REPS=100000
WINDOW=.0025

def disjoint(df):
    used=set()
    keep=[]
    for r in df.sort_values(['mass_floor','source1','source2']).itertuples():
        if r.source1 in used or r.source2 in used:continue
        used.update([r.source1,r.source2])
        keep.append(r.Index)
    return df.loc[keep].copy()

def ratios(z):
    return np.maximum(z[...,::2]/z[...,1::2],z[...,1::2]/z[...,::2])

def groups_by_characteristics(df):
    # Keep similar distances and magnitudes together in groups of about eight pairs.
    if len(df)<8:return np.zeros(len(df),int)
    a=np.log(df.plx.to_numpy())
    m=(df.mag1.to_numpy()+df.mag2.to_numpy())*.5
    points=np.column_stack([(a-a.mean())/max(np.std(a),1e-7),(m-m.mean())/max(np.std(m),1e-7)])
    lab=np.full(len(df),-1)
    num=0
    while (lab<0).sum()>=12:
        ix=np.flatnonzero(lab<0)
        center=points[ix[np.argmax(np.linalg.norm(points[ix],axis=1))]]
        use=ix[np.argsort(np.linalg.norm(points[ix]-center,axis=1))[:8]]
        lab[use]=num
        num+=1
    lab[lab<0]=num
    return lab

def simulate(df,seed=362053,grouped=False,look=False):
    if df.empty:return dict(n=0)
    values=df[['p1','p2']].to_numpy()
    assert (values>0).all()
    labels=groups_by_characteristics(df) if grouped else np.zeros(len(df),int)
    blocks=[values[labels==lab].ravel() for lab in np.unique(labels)]
    obs=ratios(values.ravel())
    rng=np.random.default_rng(seed)
    count=[]
    # Any 0.25% half-width centered on any ratio (including non-simple ratios).
    # Searching sorted endpoints avoids making the grid favor one particular fraction.
    def any_band(r,k):
        r=np.sort(r,axis=-1)
        if k<=1:return np.ones(r.shape[0],dtype=bool)
        return np.any(r[:,k-1:]*(1-WINDOW)<=r[:,:-k+1]*(1+WINDOW),axis=1)
    ob=int(np.count_nonzero(abs(obs/1.5-1)<=WINDOW))
    for offset in range(0,REPS,1000):
        p=np.column_stack([rng.permuted(np.broadcast_to(v,(1000,len(v))),axis=1) for v in blocks])
        r=ratios(p)
        delta=abs(r/1.5-1)
        batch=[(delta<=w).sum(axis=1) for w in [WINDOW,.001,.01]]
        if look:batch.append(any_band(r,ob))
        count.append(np.column_stack(batch))
    draws=np.vstack(count)
    row=dict(n=len(df),observed=ob,expected=float(draws[:,0].mean()),greater_equal=int((draws[:,0]>=ob).sum()),
             tail=(1+int((draws[:,0]>=ob).sum()))/(REPS+1),hits_narrow=int((abs(obs/1.5-1)<=.001).sum()),
             hits_wide=int((abs(obs/1.5-1)<=.01).sum()),seed=seed,draws=REPS,grouped=grouped)
    if look:row['any_ratio_tail']=(int(draws[:,3].sum())+1)/(REPS+1)
    # Exact expectation under uniform endpoint pairing. This checks the randomization.
    exact=0
    for block in blocks:
        a,b=np.triu_indices(len(block),1)
        ratio=np.maximum(block[a]/block[b],block[b]/block[a])
        exact+=int((abs(ratio/1.5-1)<=WINDOW).sum())/(len(block)-1)
    row['exact_expected']=exact
    assert abs(exact-row['expected'])<=.0001+7*np.std(draws[:,0])/np.sqrt(REPS)
    return row

def initial():
    s=pd.read_csv(HERE.parent/'prior_screen.csv',dtype={'source1':str,'source2':str})
    d=disjoint(s[s.nominal])
    assert len(d)==29 and set(d.row[abs(np.maximum(d.p1/d.p2,d.p2/d.p1)/1.5-1)<=WINDOW])=={0,15,28}
    rows=[]
    for k,x in [('main',d),('mass4',d[d.mass_floor<4]),('mass6',d[d.mass_floor<6]),('all31',disjoint(s)),('grouped',d)]:
        out=simulate(x,362052,k=='grouped',True)
        print(k,out['observed'],round(out['expected'],4),out['greater_equal'],round(out['any_ratio_tail'],5),flush=True)
        rows.append(dict(sample=k,**out))
    pd.DataFrame(rows).to_csv(HERE/'exploratory.csv',index=False)
if __name__=='__main__':initial()
