"""Extinction-corrected Gaia photometry compared with the cached MIST grid."""
from west_members import sample,root
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

def models():
    for code,metal in zip(['m0.50','m0.25','p0.00','p0.25'],[-.5,-.25,0,.25]):
        f=root.parent/'cassiopeia/data'/('UBVRIplus'+code+'.cmd')
        data=np.loadtxt(f,usecols=[0,1,4,5,-4,-3,-2,-1])
        for age in np.unique(data[:,1]):
            if not 6.5<=round(age,2)<=9.5:continue
            t=data[(data[:,1]==age)&(data[:,-1]<=1)&(data[:,4]<9)]
            if len(t)<3:continue
            points=np.c_[t[:,5]-t[:,6],t[:,4],t[:,2],t[:,3]]
            fill=[np.linspace(points[k],points[k+1],2+int(abs(points[k+1,1]-points[k,1])/.04))[1:-1]
                  for k in np.where((np.diff(t[:,0])==1)&(np.diff(t[:,-1])==0)&(abs(np.diff(points[:,1]))>.04))[0]]
            yield metal,round(age,2),np.vstack([points,*fill])

def test(fixed=False):
    d=sample().dropna(subset=['ag','ebpminrp','bp_rp','teff','logg']).reset_index(drop=True)
    t=d[d.group!='field'].sort_values('source_id').reset_index(drop=True)
    # Controls have the same broad parallax range and lie outside the core motion window.
    field=d[(d.group=='field')&(d.pm.between(.21,.49))&(abs(d.pl-.335)<.18)].reset_index(drop=True)
    df=pd.concat([t,field],ignore_index=True)
    rng=np.random.default_rng(934)
    ctrl=[]
    for row in t.itertuples():
        metric=((field.phot_g_mean_mag-row.phot_g_mean_mag)/.35)**2+((field.pl-row.pl)/.08)**2+(np.log(field.parallax_error/row.parallax_error)/.5)**2
        pool=metric.nsmallest(20).index.to_numpy()+len(t)
        ctrl.append(rng.choice(pool,4000))
    ctrl=np.array(ctrl)
    seed=t.group.isin(['35447','91779']).values
    assert seed.sum()==26
    dm=np.array([12.35]) if fixed else np.round(np.arange(11.65,13.26,.1),2)
    prefix='west_fixed_' if fixed else 'west_fit_'
    rows=[]
    for mode in (['individual','common','single','weighted'] if fixed else ['individual','common','single']):
        color=df.bp_rp-(df.ebpminrp if mode!='common' else .615)
        mag=df.phot_g_mean_mag-(df.ag if mode!='common' else 1.2)
        q=np.stack([np.broadcast_to(color.values,(len(dm),len(df)))/.08,(mag.values[None,:]-dm[:,None])/.22],axis=-1)
        best=np.inf
        for metal,age,p in models():
            points=p[:,:2]/[.08,.22]
            tree=cKDTree(points if mode=='single' else np.vstack([points,points-[0,.7526/.22]]))
            dist,ix=tree.query(q[:,np.flatnonzero(seed)])
            score=np.minimum(dist**2,16).mean(axis=1)
            if mode=='weighted':
                one=cKDTree(points)
                qseed=q[:,np.flatnonzero(seed)]
                ds=one.query(qseed)[0]
                db=one.query(qseed+[0,.7526/.22])[0]
                score=(-2*np.log(.75*np.exp(-ds**2/2)+.25*np.exp(-db**2/2)+np.exp(-8))).mean(axis=1)
            for j,v in enumerate(score):rows.append([mode,metal,age,dm[j],v])
            j=np.argmin(score)
            if score[j]<best:
                best=score[j]
                params=metal,age,dm[j]
                residual,index=tree.query(q[j])
                predicted=p[index%len(p)]
        print(mode,params,round(best,3))
        tests=[]
        for name in ['35447','91779','bright','faint']:
            w=np.flatnonzero(t.group==name)
            for feature,values in [('cmd',residual),('temperature',abs(np.log10(df.teff.values)-predicted[:,2])),('gravity',abs(df.logg.values-predicted[:,3]))]:
                measured=np.median(values[w])
                null=np.median(values[ctrl[w]],axis=0)
                tests.append([name,feature,len(w),measured,np.median(null),sum(null<=measured),len(null)])
        a=pd.DataFrame(tests,columns='group feature n observed control count_le draws'.split())
        print(a[a.feature=='cmd'].round(3).to_string(index=False))
        a.to_csv(root/f'{prefix}{mode}.csv',index=False,float_format='%.6f')
    grid=pd.DataFrame(rows,columns='mode metal log_age dm score'.split())
    # Keep the best distance at each age and metallicity.
    grid.loc[grid.groupby(['mode','metal','log_age']).score.idxmin()].to_csv(root/(prefix+'grid.csv'),index=False,float_format='%.6f')
if __name__=='__main__':
    test()
    test(True)
