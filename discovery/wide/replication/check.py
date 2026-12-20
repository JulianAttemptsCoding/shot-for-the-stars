"""Keep every member of the frozen cones, including failed astrometric cuts."""
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from freeze import OUT,read
from cones import cones
from screen import select


def audit(a,b,offset):
    field='offset' if offset else 'target'
    centers=SkyCoord(a.ora,a.odec,unit='deg') if offset else SkyCoord(a.ra,a.dec,unit='deg')
    stars=SkyCoord(b.ra,b.dec,unit='deg')
    sep=centers[:,None].separation(stars[None,:]).arcsec
    i,j=np.where(sep<=18)
    x=a.iloc[i].reset_index(drop=True)
    y=b.iloc[j].reset_index(drop=True)
    d=pd.DataFrame(dict(field=field,primary=x.source_id,secondary=y.source_id,
                        sep=sep[i,j],G=x.phot_g_mean_mag,G2=y.phot_g_mean_mag))
    d['contrast']=d.G2-d.G
    d['au']=d.sep*1000/x.parallax
    d['mass_floor']=d.au/1774*(4.74047/x.parallax)**2*((x.pmra-y.pmra)**2+(x.pmdec-y.pmdec)**2)
    var=x.parallax_error**2+y.parallax_error**2
    d['z']=abs(x.parallax-y.parallax)/np.sqrt(var)
    d['z_floor']=abs(x.parallax-y.parallax)/np.sqrt(var+.03**2)
    cuts={'self':x.source_id!=y.source_id,'radius':d.sep.between(1,17.99),
          'magnitude':d.G2<19.5,'ruwe':y.ruwe<1.4,'parallax_error':y.parallax_error>0,
          'parallax_snr':y.parallax>5*y.parallax_error,'mass':d.mass_floor<5}
    base=np.logical_and.reduce(list(cuts.values()))
    for suffix in ('','_floor'):
        z=d['z'+suffix]
        d['broad'+suffix]=base & (z<3)
        d['preferred'+suffix]=base & (z<2) & (d.au<10000) & (d.mass_floor<2)
        tests={**cuts,'parallax':z<3,'tight_parallax':z<2,
               'separation_au':d.au<10000,'tight_mass':d.mass_floor<2}
        d['failed'+suffix]=[' '.join(k for k,ok in zip(tests,vals) if not ok)
                            for vals in zip(*tests.values())]
        assert (d['failed'+suffix].eq('')==d['preferred'+suffix]).all()
    # Independent spatial join and original selection.
    old,counts=select(a,b,offset)
    assert set(zip(old.primary,old.secondary))==set(zip(d.primary[d.broad_floor],d.secondary[d.broad_floor]))
    for key in ['preferred','broad','preferred_floor','broad_floor']:
        assert d[key].sum()==counts[key]
    print(counts)
    return d


def main():
    a=read()
    b=cones(a)
    d=pd.concat([audit(a,b,k) for k in (False,True)],ignore_index=True)
    d.to_csv(OUT/'decisions.csv',index=False)
    rows=[]
    for name,g in d.groupby('field'):
        for cut,sub in [('all',g),('below6',g[g.contrast<6]),
                        ('5to6',g[(g.contrast>=5)&(g.contrast<6)]),('6plus',g[g.contrast>=6])]:
            rows.append(dict(field=name,contrast=cut,centers=len(a),
                             **{col:sub.loc[sub[col],'primary'].nunique()
                                for col in ['broad','preferred','broad_floor','preferred_floor']}))
    result=pd.DataFrame(rows)
    print(result.to_string(index=False))
    result.to_csv(OUT/'counts.csv',index=False)
    selected=d[d.preferred_floor].copy()
    print(selected[['primary','secondary','sep','contrast','mass_floor','z']].round(3).to_string(index=False))


if __name__=='__main__':
    main()
