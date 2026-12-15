"""Retrieve physical estimates and a sample free of parallax cuts."""
from west import folder,root
import requests

def fetch():
    p=folder/'phys.csv'
    if p.exists():return
    query="""SELECT TOP 80000 source_id,ra,dec,pmra,pmdec,parallax,pmra_error,pmdec_error,
    parallax_error,tentative_parallax_bias,ruwe,phot_g_mean_mag,bp_rp,radial_velocity,
    radial_velocity_error,rv_nb_transits,teff,logg,ag,ebpminrp,distance_gspphot,extinction_origin
    FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',20.44,57.34,.82))
    AND pmra BETWEEN -1.65 AND -.65 AND pmdec BETWEEN -1.64 AND -.64
    AND phot_g_mean_mag<20.5 AND ruwe<1.45"""
    r=requests.get('https://gea.esac.esa.int/tap-server/tap/sync',params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query),timeout=210)
    r.raise_for_status()
    assert r.content.startswith(b'source_id'),r.text[:200]
    p.write_bytes(r.content)
if __name__=='__main__':fetch()
