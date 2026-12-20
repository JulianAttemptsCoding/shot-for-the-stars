"""Small offline end-to-end checks on HAT 199-50537 outputs. No refetch."""
from hat import here,raw,star,light,orb,data
import pandas as pd
import numpy as np
from hashlib import sha256
def load(n):
    return pd.read_csv(here/(n+'.csv'))
def main():
    a=load('tess'); p=load('centroids'); s=load('surface'); v=load('velocity'); z=load('ztf')
    assert list(p.loc[~p.science,'sector'])==[75]
    assert p.loc[p.science,['prim_1.7_arcsec','second_1.7_arcsec']].to_numpy().max()<3.1
    assert p.loc[p.science,['prim_peak_dist_pix','second_peak_dist_pix']].to_numpy().max()<.6
    assert len(a)==8 and a.a2_masked.min()>.085
    assert len(z)==2 and set(z.band)=={'zg','zr'} and (z.rms_vsx_4>5*z.rms_local_4).all()
    assert (z.rms_half_4>1.8*z.rms_local_4).all()
    assert np.all(np.abs(v.local_period-4.02830)<.00002) and abs(v.iloc[0].chi_Kepler-orb.obj_func_value)<.001
    assert s[~s.critical].A2.max()<.0351 and s[s.critical].A2.min()>.11
    assert np.max(np.abs(np.diff(s.A2.values.reshape(2,-1),axis=0)))<.00001
    # Use actual TESS observation times and explicitly inject a small harmonic.
    from astropy.io import fits
    from hat import epoch,p0
    with fits.open(raw/'qlp394614330s14.fits') as h:
        d=h[1].data
        t=d['TIME'][d['QUALITY']==0].astype(float)
    ph=2*np.pi*(t-epoch)/p0
    sample=1+.04*np.cos(ph)-.013*np.cos(2*ph)+.02*np.sin(3*ph)
    result=light('test',t,sample)
    assert np.max(np.abs(np.array([result['a2'],result['a2_masked']])-.013))<1e-10
    # Cross-check mass function directly in SI units.
    f=orb.period*86400*(1000*orb.semi_amplitude_primary)**3*(1-orb.eccentricity**2)**1.5/(2*np.pi*6.6743e-11*1.98847e30)
    assert abs(f-star.mf)<.0001
    print('PASS, independent f =',round(f,6),'solar, injection =',round(result['a2_masked'],6))
    with (here/'inputs.sha256').open('w',encoding='ascii') as out:
        for path in sorted(raw.glob('*')):
            if path.is_file() and path.suffix!='.url':
                out.write(sha256(path.read_bytes()).hexdigest()+'  raw/'+path.name+'\n')
if __name__=='__main__': main()
