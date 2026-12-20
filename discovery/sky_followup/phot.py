"""TESS quick-look and other public photometry. No proprietary endpoints."""
import numpy as np, io
from sources import sample,raw,gaia,ids,get,here,sectors
from astropy.io import fits
from astropy.timeseries import LombScargle,BoxLeastSquares
import pandas as pd

def tic(row):
    cat=raw/f'catalogs{row.source_id}.tsv'
    rows=[l.strip().split('\t') for l in cat.read_text().splitlines() if l.strip() and l.strip()[0].isdigit()]
    row0=rows[0]
    assert float(row0[0])<1 and row0[7].strip()==row.source_id
    return int(row0[1])

def qlp(row, sector):
    num=f'{tic(row):016}'
    parts = '/'.join(num[k:k+4] for k in range(0,16,4))
    uri = f'mast:HLSP/qlp/s{sector:04}/{parts}/hlsp_qlp_tess_ffi_s{sector:04}-{num}_tess_v01_llc.fits'
    path=get(f'qlp{int(num)}s{sector}.fits','https://mast.stsci.edu/api/v0.1/Download/file',dict(uri=uri))
    with fits.open(path) as h:
        assert int(h[0].header['TICID'])==int(num)
        d=h[1].data
        use=(d['QUALITY']==0)&np.isfinite(d['TIME'])&np.isfinite(d['SAP_FLUX'])
        t=d['TIME'][use].astype(float)
        f=d['SAP_FLUX'][use].astype(float)
        return t,f/np.median(f)

def ztf(row):
    path=get('ztf'+row.source_id+'.csv','https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves',
            dict(POS=f'CIRCLE {row.ra:.7f} {row.dec:.7f} 0.0007',FORMAT='CSV'))
    z=pd.read_csv(path)
    if len(z): print(z.groupby(['filtercode','oid']).mag.agg(['size','min','median','max']))
    return z

def summary(t,f,row,sec):
    ls=LombScargle(t,f)
    grid=ls.autofrequency(minimum_frequency=0.04,maximum_frequency=20,samples_per_peak=12)
    power=ls.power(grid)
    return dict(source_id=row.source_id,tic=tic(row),sector=sec,n=len(t),peak_d=1/grid[power.argmax()],pow=power.max(),pow_p=ls.power(1/row.period),pow_p2=ls.power(2/row.period),amp=np.percentile(f,98)-np.percentile(f,2))

if __name__=='__main__':
    stats=[]
    for idx in (3,1,0,2,4,5,7):
        r=sample.iloc[idx]
        try:
            sec=[int(a['sector']) for a in sectors(r) if int(a['sector'])<1000]
            print(r.source_id,tic(r),sec,flush=True)
        except Exception as exc:
            print(exc)
            continue
        for s in (sec if idx==3 else (sec[1] if idx==1 else sec[0],sec[-1])):
            try:
                t,f=qlp(r,s)
                stats.append(summary(t,f,r,s)); print(stats[-1],flush=True)
            except Exception as exc: print(exc,flush=True)
        pd.DataFrame(stats).to_csv(here/'screen.csv',index=False)
    gaia('orbits',f'select source_id,period,period_error,t_periastron,arg_periastron,eccentricity,semi_amplitude_primary,center_of_mass_velocity,rv_n_obs_primary,rv_n_good_obs_primary,obj_func_value from gaiadr4.nss_two_body_orbit where source_id in ({ids})')
    for idx in (3,0,2,4):
        try: ztf(sample.iloc[idx])
        except Exception as exc: print(exc)
