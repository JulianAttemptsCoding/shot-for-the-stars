"""Check Gaia frequencies independently in ZTF and examine possible blending."""
from west_target import key,source,ra,dec,root,folder
import pandas as pd
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.timeseries import LombScargle
from scipy.optimize import minimize_scalar

def fit(d,f):
    time=d.hjd.to_numpy()-2459000
    x=np.column_stack([pd.get_dummies(d.oid,dtype=float),np.sin(2*np.pi*f*time),np.cos(2*np.pi*f*time)])
    e=np.hypot(d.magerr.values,.01)
    y=d.mag.values
    coef=np.linalg.lstsq(x/e[:,None],y/e,rcond=None)[0]
    res=(y-x@coef)/e
    return res@res,np.linalg.norm(coef[-2:]),np.arctan2(coef[-1],coef[-2])/(2*np.pi)

def phot(target):
    d=pd.read_csv(folder/f'ztf_{target.source_id}.csv')
    keep=SkyCoord(d.ra,d.dec,unit='deg').separation(SkyCoord(target.ra,target.dec,unit='deg')).arcsec<.8
    d=d[keep&(d.catflags==0)&d.magerr.between(.001,.12)].copy()
    d=d.sort_values('magerr').drop_duplicates('expid')
    d['delta']=d.mag-d.groupby('oid').mag.transform('median')
    scatter=d.delta.abs().groupby(d.oid).transform('median')*1.4826
    return d[(d.delta.abs()<6*np.maximum(scatter,d.magerr))&(d.groupby('oid').oid.transform('size')>=20)]

def run():
    a=pd.read_csv(folder/'aux_vari_classifier_feature.csv')
    a=a.merge(pd.read_csv(folder/'aux_vari_classifier_result.csv')).merge(pd.read_csv(root/'west_shortlist.csv'))
    rows=[]
    for t in a.itertuples():
        d=phot(t)
        for band,x in d.groupby('filtercode'):
            if len(x)<30 or not np.isfinite(t.ls_frequency):continue
            f=t.ls_frequency
            ls=LombScargle(x.hjd-2459000,x.delta,np.hypot(x.magerr,.01))
            power=ls.power(f)
            amp,phase=fit(x,f)[1:]
            rows.append([t.source_id,band,len(x),1/f,t.ls_frequency_fap_log10_g_fov,t.classifier_best_class_name,power,amp,phase])
    b=pd.DataFrame(rows,columns='source_id band n gaia_period gaia_log_fap gaia_class power amplitude phase'.split())
    b['fixed_tail']=(1-b.power)**((b.n-3)/2)
    b.to_csv(root/'west_frequency.csv',index=False,float_format='%.10g')
    print(b[b.fixed_tail<.001][['source_id','band','gaia_period','power','fixed_tail']].to_string(index=False))
    d=phot(next(pd.read_csv(root/'west_shortlist.csv').query('source_id==@key').itertuples()))
    z=d[d.filtercode=='zr']
    best=minimize_scalar(lambda f:fit(z,f)[0],bounds=(.2946,.2950),method='bounded',options={'xatol':1e-12}).x
    gaia=a.loc[a.source_id==key,'ls_frequency'].item()
    results=[]
    for band,x in d.groupby('filtercode'):
        for name,f in [('red',best),('gaia',gaia),('sidereal_minus',1.0027379-best),('solar_minus',1-best),('plus',1.0027379+best),('double',2*best),('half',best/2)]:
            results.append([band,name,len(x),1/f,*fit(x,f)])
        for year,q in x.groupby(np.floor((x.hjd-2458100)/365.25)):
            if len(q)>=30:results.append([band,'season_'+str(int(year)),len(q),1/best,*fit(q,best)])
    pd.DataFrame(results,columns='band test n period chi2 amplitude phase'.split()).to_csv(root/'west_alias.csv',index=False,float_format='%.9f')
    n=pd.read_csv(folder/'clock_ztf.csv')
    report=[]
    for oid,x in n[n.catflags==0].groupby('oid'):
        if len(x)<40:continue
        sep=SkyCoord(x.ra.mean(),x.dec.mean(),unit='deg').separation(SkyCoord(ra,dec,unit='deg')).arcsec
        ls=LombScargle(x.hjd-2459000,x.mag,np.hypot(x.magerr,.01))
        report.append([oid,x.filtercode.iloc[0],sep,len(x),x.mag.median(),ls.power(best),fit(x,best)[1]])
    pd.DataFrame(report,columns='oid band offset_arcsec n mag power amplitude'.split()).to_csv(root/'west_blend.csv',index=False,float_format='%.7f')
    print('red period',1/best)

if __name__=='__main__':run()
