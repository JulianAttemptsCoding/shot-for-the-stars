"""Check additional DR4 row groups, separately from the frozen discovery scan."""
from member_audit import *
import sys
sets=[(111,-6),(128,-7),(136,7),(230,-8),(244,8),(302,-8)]
if '--recover' in sys.argv:
    from newsky import load_region
    from clscan import find
    for l,b in sets:find(load_region(l,b))
def check(folder):
    u=pd.read_parquet(root/'groups/UCC_members.parquet',columns=['Source','name'])
    hits=[]
    groups=[]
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
                if h.rho>.64 and h.n>=9 and matching.Source.nunique()==0:
                    groups.append(m.sort_values('source_id').assign(patch=patch,seed=h.k,scale=a))
                hits.append([patch,len(d),h.k,a,h.ra,h.dec,h.n,h.outer,h.rho,h.score,h.pm,h.pn,h.pl,h.width,h.nv,h.rvstd,h.ucc,h.sep,matching.Source.nunique(),matching.name.mode().iloc[0] if len(matching) else '-'])
    result=pd.DataFrame(hits,columns='patch field_size seed scale ra dec n outer rho contrast pmra pmdec plx width nv rvstd nearest distance matched name'.split())
    result.to_csv(root/'six_fields.csv',index=False,float_format='%.6f')
    pd.concat(groups,ignore_index=True).to_csv(root/'six_candidates.csv',index=False)
    print(result[(result.rho>.64)&(result.n>=9)&(result.matched==0)].sort_values('contrast',ascending=False).round(3).to_string(index=False))
if __name__=='__main__':check(root/'groups')
