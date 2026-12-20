"""Recalculate the field and velocity diagnostics from the saved Gaia queries."""
import sys

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord

from links import query, OUT

QUERIES = {
    'colors': 'select * from gaiadr4.gaia_source where source_id in (5248201103707836928,5248201030692192896,5779382867667792128,5779383451783347328,5779382867668852864)',
    'masses': 'select source_id,m1,m1_lower,m1_upper,m2,m2_lower,m2_upper,combination_method,flag from gaiadr4.nss_masses where source_id in (5248201103707836928,5779382867667792128)',
    'fieldcheck': """select source_id,ra,dec,pmra,pmdec,parallax,parallax_error,phot_g_mean_mag,ruwe from gaiadr4.gaia_source where phot_g_mean_mag<19.5 and parallax>0 and ((1=contains(point('ICRS',ra,dec),circle('ICRS',135.793026,-66.274911,0.2)) and abs(pmra+13.665)<2 and abs(pmdec-14.609)<2) or (1=contains(point('ICRS',ra,dec),circle('ICRS',230.698496,-78.433668,0.2)) and abs(pmra+15.04)<2 and abs(pmdec+15.61)<2))""",
    'outer': """select source_id,ra,dec,pmra,pmdec,pmra_error,pmdec_error,parallax,parallax_error,phot_g_mean_mag,ruwe,bp_rp,radial_velocity,radial_velocity_error from gaiadr4.gaia_source where phot_g_mean_mag<19.5 and parallax between 3.5 and 5.5 and 1=contains(point('ICRS',ra,dec),circle('ICRS',230.698496,-78.433668,1)) and abs(pmra+15.04)<2 and abs(pmdec+15.61)<2"""
}


def summarize():
    tables={key:pd.read_csv(OUT/f'checks/{key}.csv') for key in QUERIES}
    stars=tables['colors'].set_index('source_id')
    field=tables['fieldcheck']
    out=[]
    for sid in tables['masses'].source_id:
        a=stars.loc[sid]
        home=SkyCoord(a.ra,a.dec,unit='deg')
        for d in [field,tables['outer']]:
            if sid not in set(d.source_id):
                continue
            r=home.separation(SkyCoord(d.ra,d.dec,unit='deg')).arcsec
            z=abs(a.parallax-d.parallax)/np.hypot(a.parallax_error,d.parallax_error)
            pm=np.hypot(a.pmra-d.pmra,a.pmdec-d.pmdec)
            inside=r<=(720 if d is field else 3600)
            match=inside&(d.source_id!=sid)&(z<4)&(pm<1.3)
            print(sid,inside.sum(),'rows, matching others',list(d[match].source_id))
            if d is not field:
                continue
            for k in d.index[match]:
                other=d.at[k,'source_id']
                b=stars.loc[other]
                au=r[k]*1000/a.parallax
                v=4.74047*pm[k]/a.parallax
                out.append(dict(primary=sid,other=other,sep=r[k],au=au,dpm=pm[k],vt=v,
                    mass_floor=au*v*v/1774,z=z[k],escape_3solar=np.sqrt(1774*3/au),
                    flux_ratio=(b.phot_bp_mean_flux+b.phot_rp_mean_flux)/b.phot_g_mean_flux))
    result=pd.DataFrame(out)
    result.to_csv(OUT/'context.csv',index=False)
    print(result.round(4).to_string(index=False))


if __name__=='__main__':
    if '--fetch' in sys.argv:
        for job in QUERIES.items():
            query(job)
    summarize()
