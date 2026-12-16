"""Is there a bridge to HSC 1001? Test multiple motion paths against parallel offsets."""
from west_axis import *
from west_outer import fetch
from scipy.stats import fisher_exact
def prepare():
    fetch()
    u=pd.read_parquet(folder/'UCC_members.parquet',columns=['Source','name'])
    hx=u.loc[u.name=='hsc1001','Source']
    bright=pd.read_csv(folder/'outer_physical.csv')
    assert bright.source_id.is_unique and set(bright.source_id)==set(data(0).source_id)
    bright=bright[['source_id','ag','teff','logg','ebpminrp','radial_velocity_error']]
    d=pd.concat([data(i).assign(faint=i) for i in [0,1]],ignore_index=True).merge(bright,on='source_id',how='left',validate='1:1')
    d['hsc']=d.source_id.isin(hx)
    d['known']=d.source_id.isin(u.Source)
    t=pd.read_csv(root/'west_shortlist.csv')
    d['candidate']=d.source_id.isin(t.source_id)
    h=d[d.hsc]
    assert len(h)>20
    # Robust centroids using cross-identified stars, with no new membership assignment.
    endpoints=[]
    for label,s in [('east',d[d.source_id.isin(t.source_id[t.region=='35447'])]),('west',d[d.source_id.isin(t.source_id[t.region=='91779'])]),('HSC1001',h)]:
        a=s[['ra','dec','pmra','pmdec','pl','ag','radial_velocity','radial_velocity_error']].median()
        endpoints.append([label,len(s),*a,s.radial_velocity.count()])
    e=pd.DataFrame(endpoints,columns='region n ra dec pmra pmdec pl ag rv rv_error n_rv'.split())
    return d,e

def path(d,e):
    a,b=offsets(e)[1:]
    length=np.linalg.norm(a-b)
    z=rotate(offsets(d)-a,np.arctan2(*(b-a)[::-1]))
    d=d.copy()
    d['along']=z[:,0]
    d['across']=z[:,1]
    d['t']=d.along/length
    return d,length

def link(e):
    from west_link_input import fetch_link
    fetch_link()
    q=pd.read_csv(folder/'hsc_link.csv')
    assert len(q)<145000 and q.source_id.is_unique
    q['pl']=q.parallax-q.tentative_parallax_bias
    q['faint']=(q.phot_g_mean_mag>=18.5).astype(int)
    u=pd.read_parquet(folder/'UCC_members.parquet',columns=['Source','name'])
    q['known']=q.source_id.isin(u.Source)
    q['hsc']=q.source_id.isin(u.Source[u.name=='hsc1001'])
    q['candidate']=q.source_id.isin(pd.read_csv(root/'west_shortlist.csv').source_id)
    d,length=path(q,e)
    area=(d.along>.25)&(d.along<length-.25)&(abs(d.across)<.84)
    assert sky(d[area]).separation(SkyCoord(18.73,57.63,unit='deg')).deg.max()<1.02
    for col in ['pmra','pmdec']:
        d[col+'_off']=d[col]-(e[col][1]+d.t*(e[col][2]-e[col][1]))
    d['delta']=np.hypot(d.pmra_off,d.pmdec_off)
    return d,length
def profile():
    d,e=prepare()
    e.to_csv(root/'west_endpoints.csv',index=False,float_format='%.7f')
    print(e.round(3).to_string(index=False))
    d,length=link(e)
    rows=[]
    bins=[]
    for i in [0,1]:
        q=d[(d.faint==i)&~d.known&~d.candidate].copy()
        core=(q.along>.25)&(q.along<length-.25)
        for model,t in [('west',0),('linear',q.t),('known',1)]:
            v=np.hypot(q.pmra-(e.pmra[1]+t*(e.pmra[2]-e.pmra[1])),q.pmdec-(e.pmdec[1]+t*(e.pmdec[2]-e.pmdec[1])))
            for w in [.10,.16]:
                for pl in [.08,.16]:
                    keep=abs(q.pl-.34)<pl
                    near=(v<w)&keep
                    side=(v>=.18)&(v<.30)&keep
                    for width in [.12,.20,.28]:
                        ins=core&(abs(q.across)<width)
                        off=core&(abs(q.across)>=width)&(abs(q.across)<3*width)
                        n,m=sum(ins&near),sum(ins&side)
                        a,b=sum(off&near),sum(off&side)
                        odds,p=fisher_exact([[n,m],[a,b]],alternative='greater')
                        rows.append([i,model,w,pl,width,n,m,a,b,odds,p,q.ag[ins&side].dropna().median(),q.ag[off&side].dropna().median()])
                    if model=='linear' and w==[.1,.16][i] and pl==[.08,.16][i]:
                        for j in range(4):
                            m=core&((q.along-.25)*4/(length-.5)).between(j,j+1,inclusive='left')&(abs(q.across)<.20)
                            bins.append([i,j,sum(m&near),sum(m&side)])
    a=pd.DataFrame(rows,columns='faint model pm pl width n side off off_side odds p ag_inside ag_off'.split())
    a.to_csv(root/'west_bridge.csv',index=False,float_format='%.6g')
    pd.DataFrame(bins,columns=['faint','segment','n','side']).to_csv(root/'west_segments.csv',index=False)
    print(round(length,4),bins)
    print(a.groupby(['faint','model']).p.min().round(3))

if __name__=='__main__':profile()
