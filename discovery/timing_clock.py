"""Freeze TIC 454543162 predictions from the original training inputs only."""
from contextlib import redirect_stdout
from hashlib import sha256
import io
import os
from pathlib import Path
import runpy
import shutil
import tempfile
from zipfile import ZipFile

import numpy as np
import pandas as pd
from astropy import units as u
from astropy.constants import c
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers

iers.conf.auto_download=False
ROOT=Path(__file__).resolve().parent
TRAIN=ROOT.parent/'eclipses'/'third-body'
TARGET=SkyCoord(171.9493514,-72.1907623,unit='deg').cartesian.xyz.value
SECTORS={11,12,37,38,64,65}
DATE='2026-12-17'


def original():
    # model.py writes ltte_scan.csv in its working directory. Isolate the replay.
    old=Path.cwd()
    with tempfile.TemporaryDirectory() as tmp:
        for name in ('primary_times.csv','gaia_offsets.csv'):
            shutil.copyfile(TRAIN/name,Path(tmp)/name)
        try:
            os.chdir(tmp)
            with redirect_stdout(io.StringIO()) as log:
                values=runpy.run_path(str(TRAIN/'model.py'))
            print(log.getvalue())
        finally:
            os.chdir(old)
    return values


def audit_time(m):
    assert set(m['T'].sector)==SECTORS and len(m['T'])==63
    assert list(m['G'].season)==[2017,2019]
    for sector in sorted(SECTORS):
        with ZipFile(ROOT.parent/'search/groups'/f'alias_454543162_s{sector}.zip') as archive:
            with fits.open(io.BytesIO(archive.read(archive.namelist()[0]))) as h:
                a=h[1].header
                assert a['TIMESYS']=='TDB' and a['TIMEREF']=='SOLARSYSTEM'
                assert a['BJDREFI']+a['BJDREFF']==2457000
                t=h[1].data['TIME']
                sub=m['T'].query('sector==@sector')
                assert np.nanmin(t)<sub.t.min() and sub.t.max()<np.nanmax(t)
    t,n,e=m['t'],m['n'],m['e']
    assert len(np.unique(n))==len(n) and sorted(n)[0]==0 and max(n)==602
    assert np.array_equal(np.rint((t-1599.22731789)/2.48673651),n)
    # Independent centered weighted fit.
    w=e**-2
    x=n-np.average(n,weights=w)
    y=t-np.average(t,weights=w)
    slope=(w*x@y)/(w*x@x)
    np.testing.assert_allclose([np.average(t-slope*n,weights=w),slope],m['lin'],atol=1e-9,rtol=0)
    g=pd.read_csv(TRAIN/'gaia_epoch.csv')
    tcb=g.loc[g.g_flux>0,'g_obs_time'].dropna().to_numpy()+2455197.5
    tdb=Time(tcb,format='jd',scale='tcb').tdb.jd
    approx=tcb-1.550519768e-8*(tcb-2443144.5003725)
    assert max(abs(approx-tdb))*86400<.001
    t=tdb-2457000
    a,b=m['lin']
    cycle=np.rint((t-a)/b)
    for row in m['G'].itertuples():
        use=(abs(t-row.btjd)<100)&(abs(t-a-cycle*b)<.15)
        assert use.sum()==row.n_near and abs(np.mean(cycle[use])-row.cycle)<.001
    print('linear',repr(a),repr(b),'old print errors in seconds',
          ((1599.22732-a)+(2.4867346-b)*m['n27'])*86400)
    print('TCB to TDB max approximation error seconds',max(abs(approx-tdb))*86400)


def geocenter(btjd):
    # Invert BJD arrival = geocentric arrival + Earth barycentric projection/c.
    def delay(t):
        earth=get_body_barycentric('earth',t,ephemeris='builtin').xyz
        return (np.dot(TARGET,earth.to_value(u.m))*u.m/c).to(u.s)
    b=Time(2457000.,btjd,format='jd',scale='tdb')
    t=b
    for _ in range(4):
        t=b-delay(t)
    assert abs((t+delay(t)-b).sec)<1e-5
    return t.utc.isot,delay(t).value


def design(n,lin,period=None):
    if period is None:
        return np.column_stack([np.ones_like(n),n,n*n])
    phase=2*np.pi*(lin[0]+lin[1]*n)/period
    return np.column_stack([np.ones_like(n),n,np.sin(phase),np.cos(phase)])


def predict(m,cycles):
    lin=m['lin']
    ref=lin[0]+lin[1]*cycles
    result=pd.DataFrame(dict(cycle=cycles,linear_btjd=ref))
    for name,period,key in [('quadratic',None,'cq'),('circular',m['P3'],'cl')]:
        A=design(m['N'],lin,period)/m['E'][:,None]
        H=design(cycles,lin,period)
        val=H@m[key]
        # Cross-check the original fit via QR and estimate fixed-model uncertainties.
        Q,R=np.linalg.qr(A)
        beta=np.linalg.solve(R,Q.T@(m['TT']/m['E']))
        np.testing.assert_allclose(H@beta,val,rtol=0,atol=1e-7)
        scale=np.linalg.norm(A@beta-m['TT']/m['E'])/np.sqrt(len(A)-len(beta))
        se=np.linalg.norm(np.linalg.solve(R.T,H.T),axis=0)*max(scale,1)
        result[name+'_btjd']=val
        result[name+'_offset_min']=(val-ref)*1440
        result[name+'_fixed_se_min']=se*1440
    scan=[]
    for p in m['ok'].P3_d:
        _,beta=m['fit'](design(m['N'],lin,p).T)
        scan.append(design(cycles,lin,p)@beta)
    result['scan_min_btjd']=np.min(scan,axis=0)
    result['scan_max_btjd']=np.max(scan,axis=0)
    assert np.all(np.rint((result.circular_btjd-lin[0])/lin[1])==cycles)
    assert np.all(np.rint((result.quadratic_btjd-lin[0])/lin[1])==cycles)
    return result


def freeze(name,data):
    path=ROOT/'timing'/f'{DATE}-{name}'
    path.parent.mkdir(exist_ok=True)
    if path.exists():
        if path.read_bytes()!=data:
            raise ValueError(f'{path} differs, preserve existing forecast')
    else:
        with path.open('xb') as stream:
            stream.write(data)
    return sha256(data).hexdigest()


def main():
    m=original()
    audit_time(m)
    assert list(m['n27'])==[1153,1226]
    predictions=predict(m,np.arange(603,1301))
    selected=predictions[predictions.cycle.isin(m['n27'])]
    print(selected.to_string(index=False))
    for row in selected.itertuples():
        for name in ['linear','quadratic','circular']:
            print(row.cycle,name,geocenter(getattr(row,name+'_btjd')))
    digest=freeze('forecast.csv',predictions.to_csv(index=False,float_format='%.9f',lineterminator='\n').encode())
    hashes=[f'{digest}  {DATE}-forecast.csv']
    for name in ('model.py','primary_times.csv','gaia_offsets.csv','gaia_epoch.csv'):
        hashes.append(f'{sha256((TRAIN/name).read_bytes()).hexdigest()}  ../../eclipses/third-body/{name}')
    freeze('sha256.txt',('\n'.join(hashes)+'\n').encode())
    print('forecast hash',digest)


if __name__=='__main__':
    main()
