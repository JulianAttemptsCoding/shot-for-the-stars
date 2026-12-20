"""Local cross-matches for CD-77 721. No distance prior or fitted orbit."""
import re
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from fetch import OUT, CACHE
from extend import CD,NEAR,FAR,extras
from screen import wds


def axes(s):
    a,d=np.radians([s.ra,s.dec])
    return np.array([[-np.sin(a),np.cos(a),0],
                     [-np.cos(a)*np.sin(d),-np.sin(a)*np.sin(d),np.cos(d)],
                     [np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)]])


def project(a,b):
    # Velocity expected at b if the components share a 3-D velocity and distance.
    k=4.74047/a.parallax
    v=axes(a).T @ [a.pmra*k,a.pmdec*k,18.381472]
    east,north,rv=axes(b)@v
    return np.hypot(east-b.pmra*k,north-b.pmdec*k),rv


def catalogs():
    stars=pd.read_csv(OUT/'checks/colors.csv').set_index('source_id')
    old=pd.read_csv(OUT/'checks/extra_dr3.csv').set_index('source_id')
    ids=[CD,NEAR,FAR]
    center=old.loc[ids]
    sky=SkyCoord(center.ra,center.dec,unit='deg')
    groups=pd.read_parquet(CACHE/'UCC_members.parquet',columns=['Source','RA_ICRS','DE_ICRS','name'])
    g=SkyCoord(groups.RA_ICRS,groups.DE_ICRS,unit='deg')
    assert SkyCoord(56.75,24.1167,unit='deg').separation(g).arcsec.min()<300
    pos,dist,_=sky.match_to_catalog_sky(g)
    w=wds()
    control=pd.read_csv(OUT/'matches.csv').query('known5 and wds_arcsec<5').iloc[0]
    assert SkyCoord(control.ra,control.dec,unit='deg').separation(w).arcsec.min()<5
    nearest=np.full(3,np.inf)
    with fits.open(CACHE/'jul5.fits',memmap=True) as hdul:
        data=hdul[1].data
        assert len(data)==3286529
        positives=0
        for side in ('1','2'):
            source=data['source_id'+side]
            assert not np.isin(source,ids).any()
            positives+=np.count_nonzero(source==int(control.primary))
            dec=data['dec'+side]
            keep=np.abs(dec+78.4)<1
            nearby=SkyCoord(data['ra'+side][keep],dec[keep],unit='deg')
            nearest=np.minimum(nearest,sky.match_to_catalog_sky(nearby)[1].arcsec)
        assert positives and max(nearest)<3000
    check=pd.DataFrame(dict(source_id=ids,nearest5_arcsec=nearest,
        wds_arcsec=sky.match_to_catalog_sky(w)[1].arcsec,ucc_id=center.index.isin(groups.Source),
        ucc_arcsec=dist.arcsec,nearest_cluster=groups.name.iloc[pos].values))
    check.to_csv(OUT/'outer_catalogs.csv',index=False)
    print(check.round(2).to_string(index=False))
    results=[]
    for epoch,table in [('DR3',old),('DR4',stars)]:
        a=table.loc[CD]
        for sid in (NEAR,FAR):
            b=table.loc[sid]
            z=abs(a.parallax-b.parallax)/np.hypot(a.parallax_error,b.parallax_error)
            vt,rv=project(a,b)
            results.append(dict(epoch=epoch,id=sid,z=z,vt_kms=vt,expected_rv=rv))
    print(pd.DataFrame(results).round(4).to_string(index=False))
    pd.DataFrame(results).to_csv(OUT/'outer_projection.csv',index=False)


def candidates():
    links={}
    for key in ('nss_multiplicity','nss_resolved_pair','nss_resolved_pair_supp','optical_pair',
                'resolved_pair_orbit','gbms_multiples'):
        for a,b in pd.read_csv(OUT/f'checks/extra_{key}.csv',dtype=str).itertuples(index=False,name=None):
            for v in re.findall(r'\d+',b):
                links.setdefault(frozenset((int(a),int(v))),set()).add(key)
    assert frozenset((4850065709903561600,4850065709903561728)) in links
    assert all(frozenset((a,FAR)) not in links for a in (CD,NEAR))
    supp=pd.read_csv(OUT/'extra_wdss.csv').set_index('primary')
    assert supp.loc[FAR,'hits60']==0
    x=extras()
    x['wdss60']=x.primary.map(supp.hits60)
    x['gaia_links']=['|'.join(sorted(links.get(frozenset((a,b)),[]))) for a,b in zip(x.primary,x.secondary)]
    x['minimum_mass_if_rv_true']=x.mass_floor+x.au*(x.rv2-x.gamma)**2/1774
    x.to_csv(OUT/'extra_candidates.csv',index=False)


if __name__=='__main__':
    candidates()
    catalogs()
