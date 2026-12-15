"""Check additional DR4 row groups, separately from the frozen discovery scan."""
from member_audit import *
import sys
sets=[(62,11),(317,12),(340,-12),(78,-12)]
if '--recover' in sys.argv:
    from newsky import load_region
    from clscan import find
    for l,b in sets:find(load_region(l,b))
def check(folder):
    u=pd.read_parquet(root/'groups/UCC_members.parquet',columns=['Source','name'])
    hits=[]
    for l,b in sets:
        patch=f'outer{l}_{b}_0_0'
        d=pd.read_csv(folder/(patch+'.csv')).dropna(subset=['pmra','pmdec','parallax']).reset_index(drop=True)
        sky=vectors(d.ra,d.dec)
        catalog=pd.read_csv(folder/('test_'+patch+'.csv'))
        for a,w,j in [(.12,.19,.075),(.22,.27,.095),(.065,.15,.06)]:
            v=np.c_[np.degrees(sky)/a,d.pmra/w,d.pmdec/w,d.parallax/j]
            tree=cKDTree(v)
            for h in catalog[catalog.scale==a].itertuples():
                p=v[h.k]
                for _ in range(3):p=np.median(v[tree.query_ball_point(p,1.42)],axis=0)
                m=d.iloc[tree.query_ball_point(p,1.43)]
                assert len(m)==h.n
                matching=u[u.Source.isin(m.source_id)]
                hits.append([patch,len(d),h.k,a,h.ra,h.dec,h.n,h.outer,h.rho,h.score,matching.Source.nunique(),matching.name.mode().iloc[0] if len(matching) else '-'])
    result=pd.DataFrame(hits,columns='patch field_size seed scale ra dec n outer rho contrast matched name'.split())
    result.to_csv(root/'extra_fields.csv',index=False,float_format='%.6f')
    print(result[result.rho>.6][['seed','n','matched','name']].to_string(index=False))
def validate():
    from astropy.coordinates import SkyCoord
    rows=[]
    for k,pm,pn,pl in [(70721,-8.01285,-7.28026,.41899),(95463,1.82797,-.96221,.36145)]:
        x=pd.read_csv(root/'extra_fields.csv')
        candidate=x[x.seed==k].iloc[0]
        d=pd.read_csv(root.parent/'cassiopeia/data'/f'extra{k}.csv')
        assert len(d)<100000
        sep=SkyCoord(d.ra,d.dec,unit='deg').separation(SkyCoord(candidate.ra,candidate.dec,unit='deg')).arcmin
        for floor in [.05,.15]:
            z=np.maximum(np.hypot((d.pmra-pm)/np.hypot(floor,d.pmra_error),(d.pmdec-pn)/np.hypot(floor,d.pmdec_error)),abs(d.parallax-pl)/np.hypot(.04,d.parallax_error))
            for bright in [True,False]:
                chosen=((d.phot_g_mean_mag<18.5)==bright)&(z<2.5)
                for r in [6,12,18,24]:
                    rows.append([k,floor,bright,r,sum(chosen&(sep<r)),sum(chosen&(sep>=30)&(sep<60))*r*r/2700])
    t=pd.DataFrame(rows,columns='seed floor bright radius observed expected'.split())
    t.to_csv(root/'extra_followup.csv',float_format='%.4f',index=False)
    print(t[t.radius==18].round(2).to_string(index=False))
if __name__=='__main__':
    if '--recover' in sys.argv:check(root/'groups')
    validate()
