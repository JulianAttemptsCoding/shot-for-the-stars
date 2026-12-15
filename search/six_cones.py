import requests
from pathlib import Path
root=Path(__file__).resolve().parent
def fetch():
    folder=root/'groups'
    folder.mkdir(exist_ok=True)
    for name,ra,dec,r,x,y,pl in [('west',20.44,57.34,.82,-1.15,-1.15,.28),('north',21.79,58.26,.91,-1.40,-.68,.29),('near',52.238,62.36,1.02,-.40,-.45,.97)]:
        path=folder/f'cone_{name}.csv'
        if path.exists():continue
        q=f"""SELECT TOP 190000 source_id,ra,dec,pmra,pmdec,parallax,pmra_error,pmdec_error,parallax_error,tentative_parallax_bias,phot_g_mean_mag,bp_rp,radial_velocity,ruwe FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{r})) AND pmra BETWEEN {x-1.1:.3f} AND {x+1.1:.3f} AND pmdec BETWEEN {y-1.1:.3f} AND {y+1.1:.3f} AND parallax BETWEEN {pl-.55:.3f} AND {pl+.55:.3f} AND phot_g_mean_mag<20.5 AND ruwe<1.45"""
        response=requests.get('https://gea.esac.esa.int/tap-server/tap/sync',params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=200000,QUERY=q),timeout=180)
        response.raise_for_status()
        assert response.content.startswith(b'source_id')
        path.write_bytes(response.content)
        print(name,len(response.content),flush=True)
