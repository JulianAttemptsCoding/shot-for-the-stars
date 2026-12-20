"""Apply PLAN.md unchanged after all 48 sky slices have succeeded."""
from fetch_parent import HERE,TOTAL,DIGEST
from ratio_test import disjoint,simulate,ratios,WINDOW
from pairs import search,inject
from gaia_export import get,ROOT
import numpy as np,pandas as pd
import gzip,hashlib,io,json

def parent():
    receipt=json.loads((HERE/'receipt.json').read_text())
    assert receipt[0]['first']==0 and receipt[-1]['end_exclusive']==TOTAL
    parts=[]
    last=0
    for item in receipt:
        assert item['first']==last
        raw=gzip.decompress((HERE/'chunks'/item['filename']).read_bytes())
        assert hashlib.sha256(raw).hexdigest()==item['sha256']
        d=pd.read_csv(io.BytesIO(raw),dtype={'source_id':str})
        assert len(d)==item['count']
        parts.append(d)
        last=item['end_exclusive']
    return pd.concat(parts,ignore_index=True)

def test():
    assert inject()
    assert np.allclose(ratios(np.array([2.,3.,12.,8.,5.,5.])),[1.5,1.5,1.])
    k=pd.DataFrame({'source1':['1','2','5','9'],'source2':['2','3','6','3'],'mass_floor':[2.,1.,3.,1.]})
    assert set(disjoint(k).source1)=={'2','5'}

def main():
    test()
    p=parent()
    old=set(get().source_id)
    prior=pd.read_csv(ROOT/'all_close.csv.gz',dtype={'source1':str,'source2':str})
    excluded=set(prior.source1)|set(prior.source2)
    duplicate=p.source_id.duplicated(False)
    d=p[~duplicate&~p.source_id.isin(excluded)].sort_values('source_id').reset_index(drop=True)
    assert d.source_id.is_unique and len(excluded&set(d.source_id))==0
    missing=old-set(p.source_id)
    # This parent is deliberately a superset of the earlier selection.
    assert not missing, f'{len(missing)} parents unexpectedly absent'
    obs,ctrl,false=search(d,32)
    obs.to_csv(HERE/'neighbors.csv.gz',index=False)
    ctrl.to_csv(HERE/'controls.csv',index=False)
    false.to_csv(HERE/'control_pairs.csv',index=False)
    assert not (obs.source1.isin(old)&obs.source2.isin(old)).any()
    v=obs[obs.nominal].copy()
    v.to_csv(HERE/'before_disjoint.csv',index=False)
    r=disjoint(v)
    assert not set(r.source1)&set(r.source2)
    assert r.source1.is_unique and r.source2.is_unique
    d=d.set_index('source_id')
    r['fraction_error1']=d.loc[r.source1,'period_error'].to_numpy()/r.p1
    r['fraction_error2']=d.loc[r.source2,'period_error'].to_numpy()/r.p2
    r['both_new']=~(r.source1.isin(old)|r.source2.isin(old))
    r['ratio']=np.maximum(r.p1/r.p2,r.p2/r.p1)
    r['hit']=abs(r.ratio/1.5-1)<=WINDOW
    r.to_csv(HERE/'holdout.csv',index=False)
    ids=set(r.source1)|set(r.source2)
    d.loc[sorted(ids)].to_csv(HERE/'components.csv')
    meta=dict(all_rows=len(p),duplicate_rows=int(duplicate.sum()),original=len(old),
              excluded=len(excluded),tested=len(d),within180=len(obs),before_disjoint=len(v),
              disjoint=len(r),nominal_controls=int(ctrl.loc[ctrl.draw>0,'nominal'].sum()),plan=DIGEST)
    print(meta)
    (HERE/'audit.json').write_text(json.dumps(meta,indent=2)+'\n')
    stats=[]
    for key,x in [('main',r),('both_new',r[r.both_new]),('mass4',r[r.mass_floor<4]),
                  ('precise',r[(r.fraction_error1<.002)&(r.fraction_error2<.002)]),('grouped',r)]:
        out=simulate(x,grouped=(key=='grouped'))
        print(key,out.get('n'),out.get('observed'),out.get('expected'),out.get('tail'))
        stats.append(dict(sample=key,**out))
    pd.DataFrame(stats).to_csv(HERE/'results.csv',index=False)
if __name__=='__main__':main()
