"""Check the one-day-chain alias on uncompressed epochs and synthetic reference clocks."""
from challenge import *
def main():
    data=pd.read_csv(ROOT/'epochs/p12.csv',dtype={'source_id':str})
    star='2019084161912601216'
    d=data[uses(data)&(data.source_id==star)].sort_values('obs_time_rv')
    t,y,dy=(d[k].to_numpy() for k in ['obs_time_rv','radial_velocity','radial_velocity_error'])
    groups_t=groups(t)
    best=pd.read_csv(ROOT/'period_challenge.csv',dtype={'star':str}).set_index('star').loc[star]
    rows=[]
    for p in [best.catalog,best.days_only]:
        fit=fit_clock(t,y,dy,p)
        m=design(t,p)
        unweighted=linear(m,y,np.ones_like(dy))[1]
        null=linear(m[:,:1],y,np.ones_like(dy))[1]
        rows.append(dict(period=p,r2_unweighted=1-unweighted/null,**fit))
    print([(round(row['new_period'],6),round(row['chi2_red'],3),round(row['r2_unweighted'],3)) for row in rows])
    pd.DataFrame(rows).to_csv(ROOT/'alias_refit.csv',index=False)
    def compress(v):
        return np.array([np.average(v[groups_t==k],weights=dy[groups_t==k]**-2) for k in np.unique(groups_t)])
    tt=compress(t)
    ee=np.array([1/np.sqrt(np.sum(dy[groups_t==k]**-2)) for k in np.unique(groups_t)])
    span=max(np.ptp(t[groups_t==k]) for k in np.unique(groups_t))
    print('max span',span)
    # At fixed times, synthesize the main signal at its catalog period without noise.
    X=design(t,best.catalog)
    coef=linear(X,y,dy)[0]
    for label,yy in [('observed',y),('synthetic',X@coef)]:
        result=blind(tt,compress(yy),ee)
        print(label,result)
    # Negative and positive control for the nonlinear radial velocity model.
    g=fit_clock(t,7+22*np.cos(2*np.pi*t/2.72),dy,2.72)
    assert abs(g['gamma']-7)<.02 and abs(g['new_period']-2.72)<1e-5
    assert abs(g['semi']-22)<.1
    assert linear(design(t,1.8067),y,dy)[1]>linear(design(t,best.catalog),y,dy)[1]
if __name__=='__main__':
    main()
