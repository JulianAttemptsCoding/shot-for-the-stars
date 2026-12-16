"""Supplement the cached field with Gaia physical parameters for the bright stars."""
from west import root,folder
import requests
def fetch():
    path=folder/'outer_physical.csv'
    if path.exists():return
    q="""SELECT TOP 60000 source_id,ra,dec,pmra,pmdec,parallax,tentative_parallax_bias,
    pmra_error,pmdec_error,parallax_error,phot_g_mean_mag,bp_rp,ag,ebpminrp,teff,logg,
    radial_velocity,radial_velocity_error,rv_nb_transits,ruwe FROM gaiadr4.gaia_source
    WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',20.44,57.34,2.4))
    AND pmra BETWEEN -1.55 AND -0.75 AND pmdec BETWEEN -1.55 AND -0.75
    AND phot_g_mean_mag<18.5 AND ruwe<1.45"""
    r=requests.get('https://gea.esac.esa.int/tap-server/tap/sync',params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=240)
    r.raise_for_status()
    assert r.content.startswith(b'source_id')
    path.write_bytes(r.content)
if __name__=='__main__':fetch()
