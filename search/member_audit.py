"""Recover candidates across all scales, retaining repeated source sets for the audit."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from pathlib import Path
from hashlib import md5
root=Path(__file__).resolve().parent
def vectors(a,b):
    a,b=np.radians(a),np.radians(b)
    return np.c_[np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)]
def recover(folder):
    rows=[]
    for l in [105,85,94,120,130,255,270,288]:
        patch=f'outer{l}_12_0_0'
        d=pd.read_csv(folder/(patch+'.csv')).dropna(subset=['pmra','pmdec','parallax']).reset_index(drop=True)
        sky=vectors(d.ra,d.dec)
        hits=pd.read_csv(folder/('test_'+patch+'.csv'))
        for scale,w,j in [(.12,.19,.075),(.22,.27,.095),(.065,.15,.06)]:
            v=np.c_[np.degrees(sky)/scale,d.pmra/w,d.pmdec/w,d.parallax/j]
            tree=cKDTree(v)
            for h in hits[hits.scale==scale].itertuples():
                p=v[h.k]
                for _ in range(3):
                    p=np.median(v[tree.query_ball_point(p,1.42)],axis=0)
                m=d.iloc[tree.query_ball_point(p,1.43)].sort_values('source_id')
                assert len(m)==h.n
                rows.append(m[['source_id','ra','dec']].assign(patch=patch,k=h.k,scale=h.scale,rho=h.rho,contrast=h.score))
    pd.concat(rows,ignore_index=True).to_csv(root/'audit_sources.csv',index=False,float_format='%.10f')
def audit(file):
    assert md5(file.read_bytes()).hexdigest()=='39d5affdf141bd4f2dbad6ae00435e15'
    t=pd.read_parquet(file,columns=['name','Source','RA_ICRS','DE_ICRS','Plx','pmRA','pmDE'])
    tree=cKDTree(vectors(t.RA_ICRS,t.DE_ICRS))
    a=pd.read_csv(root/'audit_sources.csv')
    seeds=set(pd.read_csv(root.parent/'cassiopeia/data/hit20282.csv').source_id)
    assert set(a[(a.k==20282)&(a.scale==.065)].source_id)==seeds
    summary=[]
    ids=pd.Index(t.Source.unique())
    def compare(label,m):
        dist,idx=tree.query(vectors(m.ra,m.dec))
        theta=np.degrees(2*np.arcsin(dist/2))*3600
        match=t.iloc[idx[theta<2]]
        counts=match.name.value_counts()
        return [*label,len(m),(ids.get_indexer(m.source_id)>=0).sum(),sum(theta<.5),sum(theta<2),min(theta),counts.index[0] if len(counts) else '-',counts.iloc[0] if len(counts) else 0]
    for (patch,k,scale),m in a.groupby(['patch','k','scale']):
        summary.append(compare([patch,k,scale,m.rho.iloc[0],m.contrast.iloc[0]],m))
    assert len(summary)==74
    for name in ['Auriga','Cassiopeia']:
        m=pd.read_csv(root.parent/name.lower()/'results/bright.csv')
        summary.append(compare([name,-1,0,None,None],m))
    r=pd.DataFrame(summary,columns='patch seed scale rho contrast n same_id within_half within_two min_arcsec leading count'.split())
    assert (r.iloc[:74].same_id==0).sum()==49
    assert r.iloc[-1].within_two==0 and r.iloc[-1].n==24
    assert r.iloc[:74].nlargest(7,'contrast').within_two.min()>=17
    r.sort_values('contrast',ascending=False).to_csv(root/'member_audit.csv',index=False,float_format='%.5f')
    print(r[(r.n>=12)&(r.rho>.6)|(r.seed==-1)].sort_values('contrast',ascending=False).round(2).to_string(index=False))
if __name__=='__main__':
    import sys
    folder=root/'groups'
    if '--recover' in sys.argv:recover(folder)
    audit(folder/'UCC_members.parquet')
