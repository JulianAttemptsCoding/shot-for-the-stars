"""Out-of-sample checks on a putative connecting population."""
from west_bridge import link,root,folder,sky,cen
import pandas as pd
import numpy as np
from scipy.stats import theilslopes,fisher_exact
from scipy.optimize import minimize
from scipy.special import expit

def model(q,features):
    x=q[features].to_numpy(dtype=float)
    y=q.target.values.astype(float)
    x=np.column_stack([np.ones(len(q)),x])
    fit=minimize(lambda b:np.sum(np.logaddexp(0,x@b)-y*(x@b)),np.zeros(x.shape[1]),jac=lambda b:x.T@(expit(x@b)-y),method='BFGS')
    assert np.max(abs(fit.jac))<.001
    mu=expit(x@fit.x)
    info=np.linalg.pinv((x.T*(mu*(1-mu)))@x)
    # Cluster the score by spatial tiles to allow local correlations.
    scores=(y-mu)[:,None]*x
    blocks=np.floor(q[['along','across']].values/.12).astype(int)
    v=pd.DataFrame(scores).groupby([blocks[:,0],blocks[:,1]]).sum().values
    se=np.sqrt((info@v.T@v@info)[1,1])
    return np.exp(fit.x[1]+np.array([0,-1.96,1.96])*se)

def main():
    e=pd.read_csv(root/'west_endpoints.csv')
    d,l=link(e)
    train=d[(d.hsc|d.candidate)&(d.logg>3.6)&d.phot_g_mean_mag.between(14,18.5)].copy()
    d['colour']=d.bp_rp-d.ebpminrp
    train['colour']=train.bp_rp-train.ebpminrp
    b,a,*_=theilslopes(train.colour,train.phot_g_mean_mag-train.ag,method='joint')
    d['offset']=abs(d.colour-a-b*(d.phot_g_mean_mag-d.ag))
    d['sequence']=(d.logg>3.6)&(d.offset<.15)
    d['inside']=abs(d.across)<.20
    d['target']=d.delta<.16
    d['mag']=d.phot_g_mean_mag-18
    d['err']=np.log(d.parallax_error)
    d['aligned']=d.pmra_off**2+d.pmdec_off**2
    rows=[]
    for i in [0,1]:
        for trim in [.25,.37]:
            area=(d.faint==i)&d.along.between(trim,l-trim)&(abs(d.across)<.60)&~d.known&~d.candidate
            for label,mask in [('all',d.pl.notna()),('parallax',abs(d.pl-.34)<.16),('sequence',(abs(d.pl-.34)<.16)&d.sequence),('poor_fit',(abs(d.pl-.34)<.16)&~d.sequence)]:
                q=d[area&mask&(d.target|d.delta.between(.18,.30))].copy()
                counts=pd.crosstab(q.inside,q.target).reindex(index=[True,False],columns=[True,False],fill_value=0).values
                odds,p=fisher_exact(counts,alternative='greater')
                features=['inside','mag','err','ag','along','across']
                h=q.dropna(subset=features)
                est=model(h,features) if len(h)>60 and counts.min()>=5 else [np.nan]*3
                rows.append([i,trim,label,*counts.ravel(),odds,p,len(h),*est])
    t=pd.DataFrame(rows,columns='faint trim sample n side off off_side odds p adjusted_n adjusted_odds low high'.split())
    t.to_csv(root/'west_link_tests.csv',index=False,float_format='%.6g')
    print(t[(t.trim==.25)&(t['sample']!='poor_fit')].round(3).to_string(index=False))
    print('training',len(train),round(b,3),round(a,3))
    t=d[d.along.between(.25,l-.25)&(abs(d.across)<.28)&~d.known&~d.candidate&d.target&(abs(d.pl-.34)<.16)]
    t.sort_values('source_id').drop(columns=['aligned','mag','err']).to_csv(root/'west_link_sample.csv',index=False,float_format='%.8f')
if __name__=='__main__':main()
