"""Independent light curve test. Compare ZTF g and r, with and without common residuals."""
from west import root,folder
import pandas as pd
import numpy as np
from astropy.timeseries import LombScargle
from astropy.coordinates import SkyCoord

def load():
    s=pd.read_csv(root/'west_activity.csv').merge(pd.read_csv(root/'west_shortlist.csv')[['source_id','ra','dec']])
    allcurves=[]
    for t in s.itertuples():
        p=folder/f'ztf_{t.source_id}.csv'
        assert p.exists(), 'Fetch all targets with west_ztf.py first'
        d=pd.read_csv(p)
        if not len(d):continue
        sep=SkyCoord(d.ra,d.dec,unit='deg').separation(SkyCoord(t.ra,t.dec,unit='deg')).arcsec
        d=d[(sep<.8)&(d.catflags==0)&d.magerr.between(.001,.12)&d.filtercode.isin(['zg','zr'])].copy()
        d=d.sort_values('magerr').drop_duplicates('expid')
        d['source_id']=t.source_id
        d['delta']=d.mag-d.groupby('oid').mag.transform('median')
        scatter=d.delta.abs().groupby(d.oid).transform('median')*1.4826
        d=d[(d.delta.abs()<6*np.maximum(scatter,d.magerr))&(d.groupby('oid').oid.transform('size')>=20)]
        allcurves.append(d[['source_id','expid','filtercode','hjd','delta','magerr']])
    q=pd.concat(allcurves,ignore_index=True)
    return s,q

def search(t,x,col):
    y=x[col].to_numpy()
    h=x.hjd.to_numpy()
    err=np.hypot(x.magerr.to_numpy(),.01)
    ls=LombScargle(h-h.min(),y,err)
    freq,power=ls.autopower(minimum_frequency=.04,maximum_frequency=6,samples_per_peak=5,method='fast')
    # Sidereal and solar cadence can produce spurious aliases.
    valid=np.ones(len(freq),bool)
    for step in [1.,1.0027379]:
        valid&=abs(freq/step-np.round(freq/step))>.004
    k=np.argmax(np.where(valid,power,-1))
    peak=freq[k]
    level=ls.false_alarm_probability(power[k],maximum_frequency=6)
    amp=np.linalg.norm(ls.model_parameters(peak)[1:])
    gaia=t.best_rotation_period
    frac=1/(peak*gaia)-1 if pd.notna(gaia) else np.nan
    gpower=ls.power(1/gaia) if pd.notna(gaia) else np.nan
    half=[]
    for subset in [h<np.median(h),h>=np.median(h)]:
        part=LombScargle(h[subset]-h.min(),y[subset],err[subset])
        b=part.model_parameters(peak)
        half.extend([part.power(peak),np.arctan2(b[2],b[1])])
    phase=abs(np.angle(np.exp(1j*(half[1]-half[3]))))/(2*np.pi)
    return [len(x),1/peak,power[k],level,amp,gaia,frac,gpower,half[0],half[2],phase]

def run():
    s,q=load()
    rows=[]
    for t in s.itertuples():
        d=q[q.source_id==t.source_id].copy()
        ref=q[q.source_id!=t.source_id].groupby('expid').delta.agg(['median','size'])
        d['clean']=d.delta-d.expid.map(ref['median'][ref['size']>=5]).fillna(0)
        for band,x in d.groupby('filtercode'):
            if len(x)<60:continue
            x=x.sort_values('hjd')
            for col in ['clean','delta']:
                rows.append([t.source_id,band,col,*search(t,x,col)])
    out=pd.DataFrame(rows,columns='source_id band variant n period power nominal_fap semiamplitude gaia frac gaia_power first second phase_gap'.split())
    out.sort_values(['source_id','band','variant']).to_csv(root/'west_periods.csv',index=False,float_format='%.9g')
    a=out[out.variant=='clean']
    print(len(a),a.source_id.nunique())
    print(a.nsmallest(8,'nominal_fap')[['source_id','band','period','power','nominal_fap','gaia','phase_gap']].round(5).to_string(index=False))

if __name__=='__main__':run()
