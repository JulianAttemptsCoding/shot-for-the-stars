"""Pair search with displaced-sky controls and synthetic injections."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from gaia_export import ROOT,get
from pathlib import Path

ARC=np.deg2rad(1/3600)
K=4.7404704635
VESC2=1774.26
RMAX=180
MINSEP=2
MAXAU=30000

def sky(df):
    a,d=np.deg2rad(df.ra.to_numpy()),np.deg2rad(df.dec.to_numpy())
    zero=np.zeros(len(a))
    e=np.column_stack([-np.sin(a),np.cos(a),zero])
    n=np.column_stack([-np.cos(a)*np.sin(d),-np.sin(a)*np.sin(d),np.cos(d)])
    r=np.column_stack([np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)])
    return r,e,n

def vectors(data):
    r,e,n=sky(data)
    transverse=e*data.pmra.to_numpy()[:,None]+n*data.pmdec.to_numpy()[:,None]
    return r,transverse

def measure(df,r,mu,i,j,dist):
    a=df.iloc[i].reset_index(drop=True)
    b=df.iloc[j].reset_index(drop=True)
    z=np.abs(a.parallax-b.parallax)/np.hypot(a.parallax_error,b.parallax_error)
    zf=np.abs(a.parallax-b.parallax)/np.sqrt(a.parallax_error**2+b.parallax_error**2+.03**2)
    par=(a.parallax+b.parallax)/2
    sep=2*np.arcsin(dist*.5)/ARC
    au=1000*sep/par
    # Condition on common distance. Compare full velocities in the same
    # Cartesian frame, including perspective across the observed angle.
    dv=K*(mu[i]-mu[j])/par.to_numpy()[:,None]+r[i]*a.center_of_mass_velocity.to_numpy()[:,None]-r[j]*b.center_of_mass_velocity.to_numpy()[:,None]
    speed=np.linalg.norm(dv,axis=1)
    dg=np.abs(a.center_of_mass_velocity-b.center_of_mass_velocity)
    dgerr=np.hypot(a.center_of_mass_velocity_error,b.center_of_mass_velocity_error)
    floor=au*speed**2/VESC2
    nominal=(sep>=MINSEP)&(au<=MAXAU)&(z<3)&(floor<8)
    # Relaxation intended for sensitivity only, not candidate selection.
    relaxed=(sep>=MINSEP)&(au<=MAXAU)&(zf<3)&(floor<12)
    res=pd.DataFrame(dict(source1=a.source_id,source2=b.source_id,kind1=a.solution_type,kind2=b.solution_type,
       ra1=a.ra,dec1=a.dec,ra2=b.ra,dec2=b.dec,mag1=a.phot_g_mean_mag,mag2=b.phot_g_mean_mag,p1=a.period,p2=b.period,
       sep=sep,au=au,plx=par,z=z,z_floor=zf,dgamma=dg,dgamma_err=dgerr,speed=speed,mass_floor=floor,
       nominal=nominal,relaxed=relaxed))
    return res

def search(df,draws=32):
    assert df.source_id.is_unique
    r,e,n=sky(df)
    _,mu=vectors(df)
    tree=cKDTree(r)
    chord=2*np.sin(RMAX*ARC/2)
    i,j=tree.query_pairs(chord,output_type='ndarray').T
    observed=measure(df,r,mu,i,j,np.linalg.norm(r[i]-r[j],axis=1))
    rows=[]
    def count(k,t):
        region=(t.sep>=MINSEP)&(t.au<=MAXAU)
        return dict(draw=k,pairs=len(t),in_region=int(region.sum()),parallax=int((region&(t.z<3)).sum()),
            nominal=int(t.nominal.sum()),relaxed=int(t.relaxed.sum()))
    rows.append(count(0,observed))
    rng=np.random.default_rng(20261220)
    hits=[]
    for k in range(1,draws+1):
        # One assignment per unordered pair in each draw. Shift the lower
        # row number alone, with random direction and radius 12–30 arcmin.
        a=rng.uniform(0,2*np.pi,len(df))[:,None]
        d=ARC*rng.uniform(720,1800,len(df))[:,None]
        off=r*np.cos(d)+(e*np.cos(a)+n*np.sin(a))*np.sin(d)
        neighbors=cKDTree(off).sparse_distance_matrix(tree,chord,output_type='ndarray')
        ids=neighbors[neighbors['i']<neighbors['j']]
        s=measure(df,r,mu,ids['i'],ids['j'],ids['v'])
        rows.append(count(k,s))
        if s.relaxed.any():
            hits.append(s.loc[s.relaxed].assign(draw=k))
    return observed,pd.DataFrame(rows),pd.concat(hits) if hits else observed.iloc[0:0].assign(draw=0)

def inject():
    # A known match straddling RA zero, plus deliberate velocity and parallax impostors.
    x=pd.DataFrame({'source_id':[str(6111813083147850392+i) for i in range(4)],
        'ra':[359.999, .001, .003,.005],'dec':[0.]*4,'pmra':[34.]*4,'pmdec':[-13.]*4,
        'parallax':[3.,3.,3.,6.],'parallax_error':[.05]*4,
        'center_of_mass_velocity':[5.,5.,105.,5.],'center_of_mass_velocity_error':[.1]*4,
        'phot_g_mean_mag':[12.]*4,'period':[2.,4.,8.,16.],'solution_type':['SB1']*4})
    p,c,h=search(x,2)
    single=p[p.nominal]
    assert len(single)==1 and abs(single.sep.iloc[0]-7.2)<1e-7
    assert single.source2.iloc[0]==x.source_id.iloc[1] and h.empty
    assert c.nominal.tolist()==[1,0,0]
    return True

def main():
    inject()
    df=get()
    # A duplicated identifier must not masquerade as two independent sources.
    dupe=df.source_id.duplicated(keep=False)
    print('excluded duplicate rows',dupe.sum(),flush=True)
    df=df.loc[~dupe].sort_values('source_id').reset_index(drop=True)
    obs,counts,controls=search(df,128)
    old=set()
    for ref in [ROOT.parent/'wide/primaries.csv',ROOT.parents[1]/'triples/targets.csv']:
        if ref.is_file():
            old.update(pd.read_csv(ref,dtype={'source_id':str},usecols=['source_id']).source_id)
    obs['prior_search']=obs.source1.isin(old)|obs.source2.isin(old)
    obs=obs.sort_values(['nominal','mass_floor'],ascending=[False,True])
    obs.to_csv(ROOT/'all_close.csv.gz',index=False)
    obs[obs.relaxed].to_csv(ROOT/'pairs.csv',index=False)
    counts.to_csv(ROOT/'controls.csv',index=False)
    controls.to_csv(ROOT/'control_matches.csv',index=False)
    print('observed',counts.iloc[0].to_dict(),'controls sum',counts.iloc[1:].sum().to_dict())
    print('old',obs.loc[obs.nominal,'prior_search'].sum())
    print(obs.loc[obs.relaxed,['source1','source2','p1','p2','sep','au','mass_floor','z']].round(3).head(10).to_string(index=False))

if __name__=='__main__':
    main()
