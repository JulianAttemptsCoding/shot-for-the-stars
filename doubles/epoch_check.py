"""Contrast Gaia catalog extrema with explicitly valid single-line epochs."""
import pandas as pd
import numpy as np

t=pd.read_csv("epoch_rv.csv")
assert not t.duplicated(["source_id","transit_id"]).any()
assert (t.rv_validity_flag==(t.rv_invalid_reason==0)).all()
q=pd.read_csv("rvs_quality.csv").set_index("source_id")
assert set(t.source_id)==set(q.index)
rows=[]
for i,d in t.groupby("source_id"):
    valid=d[d.rv_validity_flag]
    flags=(valid.radial_velocity_status.to_numpy(dtype="int64")>>55)&3
    endpoints=[]
    for col in ("rv_min_robust","rv_max_robust"):
        if pd.notna(q.loc[i,col]):
            matched=d[np.isclose(d.radial_velocity,q.loc[i,col],atol=.001,rtol=0)]
            assert len(matched)==1
            endpoints.append(int(matched.rv_invalid_reason.iloc[0]))
    print(i,endpoints)
    if i==266583779637681024:
        assert len(valid)==10 and endpoints==[512,512]
    for name,sub in [("valid",valid),("valid_no_reblend_or_deblend",valid[flags==0])]:
        if sub.empty:continue
        v=sub.radial_velocity
        w=1/sub.radial_velocity_error**2
        assert np.isfinite(v).all() and np.isfinite(w).all() and (w>0).all()
        chi2=np.sum(w*(v-np.average(v,weights=w))**2)
        rows.append(dict(source_id=i,selection=name,total=len(d),used=len(sub),
                         minimum=v.min(),maximum=v.max(),span=v.max()-v.min(),
                         formal_chi2=chi2,dof=len(sub)-1))
out=pd.DataFrame(rows)
out.to_csv("epoch_check.csv",index=False,float_format="%.5f")
print(out.to_string(index=False))
