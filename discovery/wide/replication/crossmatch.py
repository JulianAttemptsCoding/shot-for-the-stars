"""Check cross-release consistency and identify the nearest cataloged pair."""
from freeze import OUT,read,ROOT
from cones import cones
from audit import msc
from prior import records,matches
import pandas as pd
import numpy as np
from astropy.io import fits
from astropy.coordinates import SkyCoord
import astropy.units as u

PAIR=['5435385811509977472','5435385807213164032']
CONTROL=['2660434860632206976','2660434860632206720']


def catalog():
    path=OUT/'dr3.csv'
    old=pd.read_csv(path,dtype={'source_id':str})
    assert len(old)<2000 and old.source_id.is_unique
    new=cones(read()).set_index('source_id').loc[PAIR]
    sources=SkyCoord(old.ra,old.dec,unit='deg')
    # DR4 positions at J2017.5 propagated back to DR3 J2016.0.
    back=SkyCoord(new.ra-1.5*new.pmra/(3.6e6*np.cos(np.radians(new.dec))),
                  new.dec-1.5*new.pmdec/3.6e6,unit='deg')
    idx,sep,_=back.match_to_catalog_sky(sources)
    assert list(old.iloc[idx].source_id)==PAIR and max(sep.arcsec)<.1
    print('DR3 match offsets (mas)',sep.mas)
    old=old.set_index('source_id')
    print('MSC separation arcsec',msc(old.loc[PAIR]))
    for name,d in [('DR3',old.loc[PAIR]),('DR4',new)]:
        a,b=d.iloc[0],d.iloc[1]
        distance=SkyCoord(a.ra,a.dec,unit='deg').separation(SkyCoord(b.ra,b.dec,unit='deg')).arcsec
        z=abs(a.parallax-b.parallax)/np.hypot(a.parallax_error,b.parallax_error)
        vt=4.74047*np.hypot(a.pmra-b.pmra,a.pmdec-b.pmdec)/a.parallax
        print(name,'sep, z, vt, minimum M',distance,z,vt,1000*distance/a.parallax*vt**2/1774)
    for k in ['parallax','pmra','pmdec']:
        drift=old.loc[PAIR,k]-new[k]
        print('DR3-DR4',k,drift.to_list(),(drift/np.hypot(old.loc[PAIR,k+'_error'],new[k+'_error'])).to_list())
    for kind,d,pairs,coords,_ in records():
        print(kind,matches(list(map(int,PAIR)),sources[idx],pairs,coords))
    return old


def closest(old):
    # Rectangular prefilter covers the entire 90 arcsec radius at this declination.
    a=old.loc[PAIR[0]]
    pos=SkyCoord(a.ra,a.dec,unit='deg')
    with fits.open(ROOT/'search/groups/jul5.fits',memmap=True) as h:
        d=h[1].data
        assert len(d)==3286529
        control=set(map(int,CONTROL))
        rows=[]
        found=False
        for i in range(0,len(d),100000):
            p=d[i:i+100000]
            for j in np.flatnonzero(np.isin(p.source_id1,list(control))):
                if {int(p.source_id1[j]),int(p.source_id2[j])}==control:
                    found=True
            keep=np.zeros(len(p),bool)
            for k in ('1','2'):
                keep|=(abs(p['ra'+k]-a.ra)<.04)&(abs(p['dec'+k]-a.dec)<.03)
            for row in p[keep]:
                for k in ('1','2'):
                    theta=pos.separation(SkyCoord(row['ra'+k],row['dec'+k],unit='deg')).arcsec
                    if theta<=90:
                        rows.append(dict(source_id=str(row['source_id'+k]),pair_index=k,
                                         companion=str(row['source_id'+str(3-int(k))]),sep=theta,
                                         parallax=row['parallax'+k],pmra=row['pmra'+k],pmdec=row['pmdec'+k]))
    assert found
    nearby=pd.DataFrame(rows).sort_values('sep')
    assert abs(nearby.sep.min()-33.77)<.1 and not set(PAIR)&set(nearby.source_id)
    nearby.to_csv(OUT/'nearby.csv',index=False)
    print(nearby.head(4).to_string(index=False))


if __name__=='__main__':
    closest(catalog())
