"""Conditional escape-speed checks. Draws describe sensitivity, not posterior probabilities."""
from fields import *
def main():
    s=pd.read_csv(ROOT/'prior_screen.csv',dtype={'source1':str,'source2':str})
    table=pd.read_csv(FOLDER/'extra_g4.csv',dtype={'source_id':str}).set_index('source_id')
    def keyed(name):
        return pd.read_csv(FOLDER/(name+'.csv'),dtype={'source_id':str}).set_index('source_id')
    t=table.join(keyed('correlations')).join(keyed('old_extinction')).join(keyed('nss_masses')[['m1','m1_upper','m2_lower']])
    t['color0']=t.bp_rp-t.ebpminrp_gspphot
    t.to_csv(FOLDER/'mass_inputs.csv')
    f=pd.read_csv(ROOT/'period_challenge.csv',dtype={'star':str}).set_index('star')
    rng=np.random.default_rng(60198)
    out=[]
    N=150000
    for i in [12,15,28]:
        ids=[s.loc[i,'source1'],s.loc[i,'source2']]
        src=t.loc[ids]
        lo=(src.m1+src.m2_lower).sum()
        hi=2*src.m1_upper.sum()
        assert not src[['m1','m2_lower','m1_upper']].isna().any().any()
        def draw(r):
            a,b,c=r.parallax_pmra_corr,r.parallax_pmdec_corr,r.pmra_pmdec_corr
            cov=np.array([[1,a,b],[a,1,c],[b,c,1]])*np.outer([r.parallax_error,r.pmra_error,r.pmdec_error],[r.parallax_error,r.pmra_error,r.pmdec_error])
            return rng.multivariate_normal([r.parallax,r.pmra,r.pmdec],cov,N)
        a,b=(draw(r) for r in src.itertuples())
        plx=(a[:,0]+b[:,0])/2
        dm=a[:,1:]-b[:,1:]
        vt=4.74047*np.linalg.norm(dm,axis=1)/plx
        au=1000*s.loc[i,'sep']/plx
        ga,gb=(f.loc[k] for k in ids)
        dg=rng.normal(ga.gamma-gb.gamma,np.hypot(ga.gamma_err,gb.gamma_err),N)
        base=au*vt**2/1774.26
        total=base+au*dg**2/1774.26
        # Sensitivity to unmodelled motion of a photocenter, 0.15 mas/year per component.
        extra=dm+rng.normal(0,np.sqrt(2)*.15,dm.shape)
        stress=au*((4.74047*np.linalg.norm(extra,axis=1)/plx)**2+dg**2)/1774.26
        record=dict(row=i,lower=lo,equal_upper=hi,transverse05=np.quantile(base,.05),
            transverse95=np.quantile(base,.95),at_low=np.mean(total<lo),at_high=np.mean(total<hi),
            twice_sep=np.mean(2*total<hi),pm_stress=np.mean(stress<hi))
        out.append(record)
        print(i,np.round(list(record.values())[1:],4))
    pd.DataFrame(out).to_csv(FOLDER/'mass_tests.csv',index=False)
    c=t.loc['6185430931253573376']
    p=t.loc['6185430896893625472']
    print('15C z',abs(c.parallax-p.parallax)/np.hypot(c.parallax_error,p.parallax_error),'escape4',np.sqrt(1774.26*4/810))
if __name__=='__main__':main()
