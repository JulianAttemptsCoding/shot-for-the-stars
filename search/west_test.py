from west import root,folder
import pandas as pd
import numpy as np
import io
import astropy.units as u
from astropy.coordinates import SkyCoord
from scipy.stats import theilslopes
from scipy.spatial import cKDTree
def sky(d):
    return SkyCoord(d.ra,d.dec,unit='deg')
def vec(d):
    return sky(d).cartesian.xyz.value.T
def table(name):
    lines=[l for l in (folder/f'west_{name}.tsv').read_text(encoding='utf8').splitlines() if l and not l.startswith('#')]
    return pd.read_csv(io.StringIO('\n'.join([lines[0]]+lines[3:])),sep='\t')
s=pd.read_csv(root/'six_candidates.csv')
cat=pd.read_csv(root/'six_fields.csv').set_index('seed')
g=pd.read_csv(folder/'west_stars.csv')
g['pl']=g.parallax-g.tentative_parallax_bias
q=pd.read_csv(folder/'cone_west.csv')
q['pl']=q.parallax-q.tentative_parallax_bias
prior=pd.read_parquet(folder/'UCC_members.parquet',columns=['name','RA_ICRS','DE_ICRS','pmRA','pmDE','Plx'])
prior=prior.rename(columns={'RA_ICRS':'ra','DE_ICRS':'dec'})
cen=SkyCoord(20.44,57.34,unit='deg')
near=prior[sky(prior).separation(cen).deg<2].groupby('name')
z=near[['ra','dec','pmRA','pmDE','Plx']].median()
z['n']=near.size()
z['offset']=np.hypot(z.pmRA+1.15,z.pmDE+1.15)
z.sort_values('offset').to_csv(root/'west_neighbours.csv',float_format='%.5f')
x,y=np.mgrid[-38:39,-38:39]
grid=cen.spherical_offsets_by(x.ravel()*u.arcmin,y.ravel()*u.arcmin)
grid=grid[grid.separation(cen).arcmin<38]
for k in [35447,91779]:grid=grid[grid.separation(SkyCoord(cat.loc[k].ra,cat.loc[k].dec,unit='deg')).arcmin>12]
rng=np.random.default_rng(12347)
data=[]
sets={}
def getweights(t):
    return 1/(t.parallax_error**2+.015**2)
for k in [35447,91779]:
    c=cat.loc[k]
    t=g[g.source_id.isin(s[s.seed==k].source_id)].sort_values('source_id')
    assert len(t)==int(c.n)
    sets[k]=t
    pm,pn=t.pmra.median(),t.pmdec.median()
    pl=np.average(t.pl,weights=getweights(t))
    rho=sky(q).separation(SkyCoord(c.ra,c.dec,unit='deg')).arcmin
    residual=np.maximum(np.hypot((q.pmra-pm)/np.hypot(.05,q.pmra_error),(q.pmdec-pn)/np.hypot(.05,q.pmdec_error)),abs(q.pl-pl)/np.hypot(.02,q.parallax_error))
    for low,hi in [(0,18.5),(18.5,20.5)]:
        for cut in [1.8,2.5,3.2]:
            select=(q.phot_g_mean_mag>=low)&(q.phot_g_mean_mag<hi)&(residual<cut)
            for r in [3,6,10]:
                n=sum(select&(rho<r))
                control=cKDTree(vec(q[select])).query_ball_point(grid.cartesian.xyz.value.T,2*np.sin(np.radians(r/60)/2),return_length=True)
                data.append([k,low,hi,cut,r,n,control.mean(),control.max(),(control>=n).mean(),len(grid)])
    print(k,'pl, pm, ag, distance, rv',round(pl,4),round(pm,3),round(pn,3),round(t.ag.median(),2),round(t.distance_gspphot.median()),t.radial_velocity.count())
    for name in ['apogee','lamost']:
        ref=table(name)
        j,dist,_=sky(t).match_to_catalog_sky(SkyCoord(ref._RAJ2000,ref._DEJ2000,unit='deg'))
        print(name,sum(dist.arcsec<2),ref.iloc[j[dist.arcsec<2]][[h for h in ('HRV','s_HRV','z') if h in ref]].to_dict('records'))
r=pd.DataFrame(data,columns='seed low high cut radius observed control_mean maximum fraction_ge n_control'.split())
r.to_csv(root/'west_controls.csv',index=False,float_format='%.6f')
print(r[(r.cut==2.5)&(r.radius==6)].round(3).to_string(index=False))
def resample(t):
    v=rng.integers(len(t),size=(10000,len(t)))
    w=getweights(t).values[v]
    return np.c_[np.sum(w*t.pl.values[v],axis=1)/w.sum(axis=1),np.median(t.pmra.values[v],axis=1),np.median(t.pmdec.values[v],axis=1)]
dif=resample(sets[35447])-resample(sets[91779])
print('differences',np.quantile(dif,[.025,.5,.975],axis=0).round(4))
# Match to separate PS1 observations and test the fitted scatter on local controls.
d3=pd.read_csv(folder/'west3.csv')
rows=[]
for k,t in sets.items():
    rng=np.random.default_rng(12347+k)
    p=pd.read_csv(folder/f'colour{k}.csv').rename(columns={'raMean':'ra','decMean':'dec'})
    assert len(p)<100000
    c=cat.loc[k]
    stars=q[sky(q).separation(SkyCoord(c.ra,c.dec,unit='deg')).arcmin<12].copy().reset_index(drop=True)
    tree=cKDTree(vec(p))
    dist,j=tree.query(vec(stars),k=2)
    ps=p.iloc[j[:,0]]
    stars['gi']=(ps.gMeanPSFMag-ps.iMeanPSFMag).to_numpy()
    stars['i']=ps.iMeanPSFMag.values
    ok=(dist[:,0]*206265<.15)&(dist[:,1]*206265>1)
    for band in 'gi':
        ok&=(ps[band+'MeanPSFMag'].to_numpy()>14)&ps[band+'MeanPSFMagErr'].between(.00001,.08).to_numpy()
    a=stars[ok&stars.source_id.isin(t.source_id)].sort_values('source_id')
    v=stars[ok&~stars.source_id.isin(t.source_id)].sort_values('source_id')
    arr=v[['i','gi']].to_numpy()
    pool=[np.flatnonzero(abs(v.phot_g_mean_mag.values-h)<.25) for h in a.phot_g_mean_mag]
    def draw(pool):
        ids=np.full((5000,len(a)),-1)
        print(k,'n, min pool',len(a),min(map(len,pool)))
        for m in np.argsort(list(map(len,pool))):
            left=np.arange(len(ids))
            for _ in range(100):
                picks=rng.choice(pool[m],len(left))
                good=~(ids[left]==picks[:,None]).any(axis=1)
                ids[left[good],m]=picks[good]
                left=left[~good]
                if not len(left):break
        assert ids.min()>=0
        data=np.concatenate([a[['i','gi']].to_numpy()[None,:,:],arr[ids]],axis=0)
        x,y=data[:,:,0],data[:,:,1]
        ia,ib=np.triu_indices(len(a),1)
        with np.errstate(divide='ignore',invalid='ignore'):
            slopes=(y[:,ia]-y[:,ib])/(x[:,ia]-x[:,ib])
        slopes[~np.isfinite(slopes)]=np.nan
        res=y-np.nanmedian(slopes,axis=1)[:,None]*x
        mad=np.median(abs(res-np.median(res,axis=1)[:,None]),axis=1)
        return mad,len(ids)
    mad,trials=draw(pool)
    # Keep the closest available field stars in measured motion and parallax.
    score=np.hypot(np.hypot(v.pmra-t.pmra.median(),v.pmdec-t.pmdec.median()),3*(v.pl-t.pl.median())).values
    restricted=[b[np.argsort(score[b])[:20]] for b in pool]
    tighter,_=draw(restricted)
    pair=t.merge(d3,on='source_id',suffixes=['','_3'])
    dpm=np.hypot(pair.pmra_3-c.pmra,pair.pmdec_3-c.pmdec)
    rows.append([k,len(t),len(a),len(v),mad[0],np.median(mad[1:]),sum(mad[1:]<=mad[0]),trials,np.median(tighter[1:]),sum(tighter[1:]<=tighter[0]),len(pair),np.nanmedian(dpm),np.nanmedian(pair.parallax_3),np.average(t.pl,weights=getweights(t)),t.pmra.median(),t.pmdec.median(),t.ag.median()])
a=pd.DataFrame(rows,columns='seed n usable controls scatter median_control count_le trials matched_median matched_le DR3_ids DR3_median_offset DR3_pl DR4_corrected_pl pmra pmdec ag'.split())
print(a.round(4).to_string(index=False))
a.to_csv(root/'west_photometry.csv',index=False,float_format='%.6f')
pd.DataFrame(np.quantile(dif,[.025,.5,.975],axis=0),columns=['delta_pl','delta_pmra','delta_pmdec'],index=[.025,.5,.975]).to_csv(root/'west_offsets.csv',index_label='quantile',float_format='%.6f')

from astropy.io.votable import parse_single_table
infra=pd.read_csv(folder/'west_infra.csv',dtype={'cc_flg':str})
assert len(infra)<90000
infra=infra[(infra.ph_qual=='AAA')&(infra.cc_flg=='000')]
survey={}
for name in ['spec','medspec']:
    d=parse_single_table(str(folder/f'west_{name}.xml')).to_table(use_names_over_ids=True)
    if name=='medspec':
        j,dist,_=SkyCoord(d['ra_obs'].data,d['dec_obs'].data,unit='deg').match_to_catalog_sky(sky(sets[35447]))
        a=d[dist.arcsec<2]
        assert set(a['gaia_source_id'].astype(str))=={'413000279918923776'}
        a['obsdate','band','snr','coadd','rv_br1','rv_br1_err','rv_br_flag','rv_lasp1'].write(root/'west_velocity.csv',format='ascii.csv',overwrite=True)
    survey[name]=SkyCoord(d['ra_obs'].data,d['dec_obs'].data,unit='deg')
for name in ['apogee','lamost']:
    d=table(name)
    survey[name]=SkyCoord(d._RAJ2000,d._DEJ2000,unit='deg')
sd=pd.read_csv(folder/'west_simbad.csv')
assert len(sd)<10000
survey['simbad']=sky(sd)
survey['clean_2mass']=sky(infra)
cross=[]
for k,t in sets.items():
    for name,coords in survey.items():
        j,d,_=sky(t).match_to_catalog_sky(coords)
        cross.append([k,name,len(coords),sum(d.arcsec<1),sum(d.arcsec<2),sum(d.arcsec<5)])
pd.DataFrame(cross,columns='seed survey rows within1arcsec within2arcsec within5arcsec'.split()).to_csv(root/'west_cross.csv',index=False)
print(cross)
