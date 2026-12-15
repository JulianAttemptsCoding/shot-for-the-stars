"""Estimate parallax without preselecting on measured parallax or colour."""
from west_members import sample,sky,root
import numpy as np
import pandas as pd
from scipy.stats import norm

def fit(t,field,floor):
    # Smooth empirical comparison density, matched by G. Field includes measurement noise.
    mu=np.linspace(.15,.55,401)
    bg=[]
    for row in t.itertuples():
        ids=(field.phot_g_mean_mag-row.phot_g_mean_mag).abs().nsmallest(100).index
        bg.append(norm.pdf(row.pl,field.loc[ids,'pl'].values,.045).mean())
    bg=np.maximum(bg,1e-12)
    sig=np.hypot(t.parallax_error.values,floor)
    density=norm.pdf(t.pl.values[None,:],mu[:,None],sig)
    ratio=density/bg
    weights=np.arange(0,1.001,.02)
    ll=np.array([np.log(np.maximum(1+w*(ratio-1),1e-100)).sum(axis=1) for w in weights])
    ix,j=np.unravel_index(ll.argmax(),ll.shape)
    profile=ll.max(axis=0)
    region=mu[profile>=profile[j]-1.92]
    w=weights[ix]
    prob=w*ratio[j]/np.maximum(1+w*(ratio[j]-1),1e-100)
    return [len(t),mu[j],region.min(),region.max(),w,profile[j],sum(prob>.8)],profile,prob

def main():
    d=sample().dropna(subset=['pl','parallax_error'])
    ref=pd.read_csv(root/'six_fields.csv').set_index('seed').loc[[35447,91779]]
    rows=[]
    compare=[]
    members=[]
    for faint in [0,1]:
        q=d[(d.phot_g_mean_mag>=18.5)==bool(faint)]
        field=q[q.pm.between(.22,.40)]
        for limit in ([.10,.16] if not faint else [.16,.22]):
            x=q[q.pm<limit]
            for floor in [.005,.015,.030]:
                curves=[]
                for name,mask in [('35447',sky(x).separation(sky(ref.iloc[0])).arcmin<8),('91779',sky(x).separation(sky(ref.iloc[1])).arcmin<8),('between',(x.nearest>=8)&(x.r<24)),('outer',(x.r>=27)&(x.r<48)&(x.nearest>=8))]:
                    t=x[mask].sort_values('source_id')
                    result,profile,p=fit(t,field,floor)
                    rows.append([faint,limit,floor,name,*result])
                    if name!='outer':
                        curves.append(profile)
                        if limit==.16 and floor==.015:
                            members.extend([faint,name,r.source_id,r.pl,r.parallax_error,r.radial_velocity,pr] for r,pr in zip(t.itertuples(),p))
                profiles=np.array(curves)
                shared=profiles.sum(axis=0)
                compare.append([faint,limit,floor,.15+shared.argmax()*.001,2*(profiles.max(axis=1).sum()-shared.max()),2*(profiles[:2].max(axis=1).sum()-profiles[:2].sum(axis=0).max())])
    out=pd.DataFrame(rows,columns='faint radius floor region n mu lower upper fraction log_gain strong'.split())
    out.to_csv(root/'west_mixture.csv',index=False,float_format='%.6f')
    c=pd.DataFrame(compare,columns='faint radius floor shared_mu separate_gain_2logL peaks_gain_2logL'.split())
    c.to_csv(root/'west_shared.csv',index=False,float_format='%.6f')
    a=pd.DataFrame(members,columns='faint region source_id pl sigma rv component_weight'.split())
    a.to_csv(root/'west_uncut.csv',index=False,float_format='%.8f')
    print(out[(out.floor==.015)&(out.radius==.16)].round(3).to_string(index=False))
    print(c[c.radius==.16].round(3).to_string(index=False))
if __name__=='__main__':main()
