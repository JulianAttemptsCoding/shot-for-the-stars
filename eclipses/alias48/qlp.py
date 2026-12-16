"""Independent reduction check. Derive the clock from QLP flux before reading our fit."""
import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from measure import ROOT, CACHE, save


def detect(sector):
    path = CACHE/f'alias_qlp{sector}'
    if not path.exists():
        uri = (f'mast:HLSP/qlp/s{sector:04}/0000/0001/7008/1245/'
               f'hlsp_qlp_tess_ffi_s{sector:04}-0000000170081245_tess_v01_llc.fits')
        r = requests.get('https://mast.stsci.edu/api/v0.1/Download/file',
                         params={'uri':uri},timeout=100)
        r.raise_for_status()
        assert r.content.startswith(b'SIMPLE')
        path.write_bytes(r.content)
    with fits.open(path) as hd:
        assert int(hd[0].header['TICID'])==170081245
        d = hd[1].data
        good = (d['QUALITY']==0)&np.isfinite(d['SAP_FLUX'])&np.isfinite(d['TIME'])
        time = d['TIME'][good]
        flux = d['SAP_FLUX'][good]/np.median(d['SAP_FLUX'][good])
    low = time[flux<.8]
    for event in np.split(low,np.flatnonzero(np.diff(low)>.3)+1):
        if len(event)<3:
            continue
        # Midpoint of ingress and egress at a fixed flux, with linear interpolation.
        i,j = np.searchsorted(time,event[[0,-1]])
        if i==0 or j==len(time)-1:
            continue
        gap = max(time[i]-time[i-1],time[j+1]-time[j])
        if gap > 1.5*np.median(np.diff(time)):
            print('Skipped gap at sector',sector,'near',event.mean(),'gap hours',gap*24)
            continue
        def cross(a,b):
            return time[a]+(.8-flux[a])*(time[b]-time[a])/(flux[b]-flux[a])
        mid = (cross(i-1,i)+cross(j+1,j))/2
        yield dict(sector=sector,mid=mid,depth=1-min(flux[i:j+1]),
                   crossing_gap_min=1440*gap)


def main():
    q = pd.DataFrame([r for i in (7,34,61,88) for r in detect(i)])
    step = np.median(np.diff(q.mid)[np.diff(q.mid)<25])
    q['k'] = np.rint((q.mid-q.mid.iloc[0])/step).astype(int)
    q['deep'] = q.k%2==1
    assert q.k.is_unique and q.depth[q.deep].min()>q.depth[~q.deep].max()
    periods = [np.polyfit(g.k/2,g.mid,1)[0] for _,g in q.groupby('deep')]
    print('Spacing and same-depth periods',step,periods)
    e = pd.read_csv(ROOT/'eclipses.csv')
    out = q.merge(e[['k','mid','sector']],on=['sector','k'],suffixes=('_qlp','_cutout'),validate='1:1')
    assert len(q)==len(out)
    out['difference_min'] = 1440*(out.mid_qlp-out.mid_cutout)
    print(out[['sector','k','depth','crossing_gap_min','difference_min']].round(3).to_string(index=False))
    save(out,'qlp.csv')


if __name__=='__main__':
    main()
