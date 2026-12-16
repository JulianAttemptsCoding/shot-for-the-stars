"""Photometric rotation occurrence relative to matched local stars."""
from west_members import sample,root,folder
import pandas as pd
import numpy as np
from scipy.spatial import cKDTree

def compare():
    d=sample()
    s=pd.read_csv(root/'west_shortlist.csv')
    r=pd.read_csv(folder/'rot_local.csv')
    assert r.source_id.is_unique and len(r)<30000
    a=pd.read_csv(folder/'aux_vari_rotation_modulation.csv')
    assert set(r.source_id)&set(s.source_id)==set(a.source_id)
    d['reported']=d.source_id.isin(a.source_id.tolist()+r.source_id.tolist())
    d=d.merge(r,on='source_id',how='left',validate='1:1')
    d['period']=d.best_rotation_period.notna()
    d['multi']=d.period&(d.num_valid_segments>=2)
    d['fast']=d.multi&(d.best_rotation_period<1)
    ids=s.source_id
    t=d[d.source_id.isin(ids)].sort_values('source_id')
    assert len(t)==42
    cols='source_id reported best_rotation_period best_rotation_period_fap num_valid_segments mean_fit_amplitude'.split()
    out=t[cols].merge(s[['source_id','region','teff','phot_g_mean_mag','bp_rp']])
    for name,keep in [('ap_xp',['age_flame','age_flame_lower','age_flame_upper','flags_flame']),('nss_multiplicity',['number_of_pairs']),('all_source_rvs',['rv_median','rv_median_error','rv_invalid_reason'])]:
        h=pd.read_csv(folder/f'aux_{name}.csv')
        out=out.merge(h[['source_id']+keep],on='source_id',how='left',validate='1:1')
    out.to_csv(root/'west_activity.csv',index=False)
    rows=[]
    for variant,features in [('colour',{'phot_g_mean_mag':.3,'bp_rp':.12}),('physical',{'phot_g_mean_mag':.5,'bp_rp':.2,'pl':.10,'teff':600,'logg':.5}),('precision',{'phot_g_mean_mag':.4,'bp_rp':.18,'pl':.09,'parallax_error':.02,'ruwe':.08})]:
        x=d[list(features)]/list(features.values())
        valid=x.notna().all(axis=1)
        f=d[valid&~d.source_id.isin(ids)&(d.pm>.18)]
        train=t[valid.loc[t.index].values]
        assert len(train)==42
        _,pools=cKDTree(x.loc[f.index]).query(x.loc[train.index],k=20)
        # Draw distinct controls without replacement within a realization.
        rng=np.random.default_rng(13537)
        chosen=np.full((20000,len(train)),-1)
        for j,options in enumerate(pools):
            left=np.arange(len(chosen))
            for _ in range(100):
                picks=rng.choice(options,len(left))
                ok=~(chosen[left,:j]==picks[:,None]).any(axis=1)
                chosen[left[ok],j]=picks[ok]
                left=left[~ok]
                if not len(left):break
        assert chosen.min()>=0
        for stat in ['reported','period','multi','fast']:
            target=train[stat].sum()
            sims=f[stat].to_numpy()[chosen].sum(axis=1)
            rows.append([variant,stat,len(f),target,sims.mean(),sum(sims>=target),len(sims)])
    b=pd.DataFrame(rows,columns='matching statistic field observed mean count_ge draws'.split())
    print(b.round(3).to_string(index=False))
    b.to_csv(root/'west_rotation_controls.csv',index=False)
if __name__=='__main__':compare()
