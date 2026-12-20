"""Fixed Gaia screen and symmetric checks against public prior-pair lists."""
import argparse
import re

import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import SkyCoord, search_around_sky
from astropy.io import fits

from fetch import CACHE, OUT, targets


def select(a, b, offset):
    centers = SkyCoord(a.ora, a.odec, unit='deg') if offset else SkyCoord(a.ra, a.dec, unit='deg')
    i,j,r,_ = search_around_sky(centers, SkyCoord(b.ra,b.dec,unit='deg'), 17.99*u.arcsec)
    x,y = a.iloc[i].reset_index(drop=True), b.iloc[j].reset_index(drop=True)
    dp = np.hypot(x.pmra-y.pmra, x.pmdec-y.pmdec)
    vt = 4.74047*dp/x.parallax
    au = 1000*r.arcsec/x.parallax
    m = au*vt**2/1774
    err = np.hypot(x.parallax_error,y.parallax_error)
    z = abs(x.parallax-y.parallax)/err
    zf = abs(x.parallax-y.parallax)/np.hypot(err,.03)
    usable = ((r.arcsec>=1) & (x.source_id!=y.source_id) & (y.phot_g_mean_mag<19.5)
              & (y.ruwe<1.4) & (y.parallax>5*y.parallax_error) & (y.parallax_error>0))
    base = usable & (m<5)
    core = base & (m<2) & (au<10000)
    good = core & (z<2)
    sensitivity = core & (zf<2)
    result = pd.DataFrame(dict(primary=x.source_id,secondary=y.source_id,
        ra=x.ra,dec=x.dec,ra2=y.ra,dec2=y.dec,G=x.phot_g_mean_mag,G2=y.phot_g_mean_mag,
        period=x.period,sep=r.arcsec,au=au,dpm=dp,vt=vt,mass_floor=m,
        parallax_z=z,z_floor=zf,gamma=x.center_of_mass_velocity,
        gamma_err=x.center_of_mass_velocity_error,rv2=y.radial_velocity,
        rv2_err=y.radial_velocity_error,preferred=good,preferred_floor=sensitivity))
    counts = dict(field='offset' if offset else 'target',centers=len(a),
                  neighbors=int(sum((r.arcsec>=1)&(x.source_id!=y.source_id))),usable=int(usable.sum()),
                  broad=int((base&(z<3)).sum()),preferred=int(good.sum()),
                  broad_floor=int((base&(zf<3)).sum()),preferred_floor=int(sensitivity.sum()))
    return result[base & (zf<3)].copy(),counts


def wds():
    lines = []
    for k in range(1,5):
        lines.extend((CACHE/f'jul_wdsnewerweb{k}.txt').read_text(encoding='latin1').splitlines())
    coords = []
    for line in lines:
        if not re.match(r'^\d{5}[+-]\d{4}',line):
            continue
        c = line[112:130]
        try:
            ra = 15*(int(c[:2])+int(c[2:4])/60+float(c[4:9])/3600)
            dec = (1 if c[9]=='+' else -1)*(int(c[10:12])+int(c[12:14])/60+float(c[14:])/3600)
        except ValueError:
            ra = 15*(int(line[:2])+int(line[2:5])/600)
            dec = (1 if line[5]=='+' else -1)*(int(line[6:8])+int(line[8:10])/60)
        coords.append((ra,dec))
    assert len(coords)>150000
    return SkyCoord(*np.array(coords).T,unit='deg')


def priors(t):
    sky = SkyCoord(t.ra,t.dec,unit='deg')
    t['wds_arcsec'] = sky.match_to_catalog_sky(wds())[1].arcsec
    wanted = set(t.primary) | set(t.secondary)
    linked, components = set(),set()
    nearest = np.full(len(t),np.inf)
    with fits.open(CACHE/'jul5.fits',memmap=True) as hdul:
        data = hdul[1].data
        assert len(data)==3286529
        for start in range(0,len(data),100000):
            d = data[start:start+100000]
            keep = np.isin(d.source_id1,list(wanted)) | np.isin(d.source_id2,list(wanted))
            for a,b in zip(d.source_id1[keep],d.source_id2[keep]):
                linked.add(tuple(sorted((a,b))))
                components.update((a,b))
            for j in ('1','2'):
                catalog = SkyCoord(d['ra'+j],d['dec'+j],unit='deg')
                nearest = np.minimum(nearest,sky.match_to_catalog_sky(catalog)[1].arcsec)
    t['known5'] = [tuple(sorted(p)) in linked for p in zip(t.primary,t.secondary)]
    t['component5'] = t.primary.isin(components)|t.secondary.isin(components)
    t['near5_arcsec'] = nearest
    t['shortlist'] = t.preferred & (t.wds_arcsec>45) & ~t.component5 & (nearest>20)
    return t


def screen(partial=False):
    a = targets()
    files = {i:CACHE/f'wide17_{i}.csv' for i in range(0,len(a),40)}
    available = [i for i,f in files.items() if f.exists()]
    if not partial:
        assert len(available)==len(files)==60
    a = pd.concat([a.iloc[i:i+40] for i in available],ignore_index=True)
    b = pd.concat([pd.read_csv(files[i]) for i in available],ignore_index=True).drop_duplicates('source_id')
    assert a.source_id.isin(b.source_id).all()
    real,c1 = select(a,b,False)
    false,c2 = select(a,b,True)
    print(c1,c2,flush=True)
    if partial:
        print(real[real.preferred][['primary','secondary','sep','mass_floor','parallax_z']].head().to_string(index=False))
        return
    real = priors(real).sort_values(['shortlist','parallax_z'],ascending=[False,True])
    print('known 5kpc',real.known5.sum(),'within WDS 45',sum(real.wds_arcsec<=45),'shortlist',real.shortlist.sum())
    real.to_csv(OUT/'matches.csv',index=False)
    false.to_csv(OUT/'offsets.csv',index=False)
    pd.DataFrame([c1,c2]).to_csv(OUT/'counts.csv',index=False)
    b.sort_values('source_id').to_csv(OUT/'neighbors.csv.gz',compression={'method':'gzip','mtime':0},index=False)


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--partial',action='store_true')
    screen(parser.parse_args().partial)
