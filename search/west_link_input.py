"""Wider motion bounds around the possible western extension."""
from west import folder
import requests
def fetch_link():
    p=folder/'hsc_link.csv'
    if p.exists():return
    q="""SELECT TOP 145000 source_id,ra,dec,pmra,pmdec,pmra_error,pmdec_error,parallax,parallax_error,
    tentative_parallax_bias,phot_g_mean_mag,bp_rp,ag,ebpminrp,teff,logg,radial_velocity,radial_velocity_error,ruwe
    FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',18.73,57.63,1.08))
    AND pmra BETWEEN -1.8 AND -.4 AND pmdec BETWEEN -1.75 AND -.35
    AND phot_g_mean_mag<20.5 AND ruwe<1.45"""
    r=requests.get('https://gea.esac.esa.int/tap-server/tap/sync',params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=210)
    r.raise_for_status()
    assert r.content.startswith(b'source_id')
    p.write_bytes(r.content)
if __name__=='__main__':fetch_link()
