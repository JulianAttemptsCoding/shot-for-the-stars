from west import folder,root
import requests

def fetch():
    # Bound the download while fully covering the fixed windows.
    for i,(low,hi) in enumerate([(0,18.5),(18.5,20.5)]):
        path=folder/f'assoc{i}.csv'
        if path.exists():continue
        query=f"""SELECT TOP 180000 source_id,ra,dec,pmra,pmdec,parallax,pmra_error,pmdec_error,parallax_error,tentative_parallax_bias,phot_g_mean_mag,bp_rp,radial_velocity,ruwe
        FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',20.44,57.34,2.4))
        AND pmra BETWEEN -1.55 AND -0.75 AND pmdec BETWEEN -1.55 AND -0.75
        AND phot_g_mean_mag>={low} AND phot_g_mean_mag<{hi} AND ruwe<1.45"""
        r=requests.get('https://gea.esac.esa.int/tap-server/tap/sync',params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query),timeout=240)
        r.raise_for_status()
        assert r.content.startswith(b'source_id')
        path.write_bytes(r.content)
        print(i,len(r.content),flush=True)
if __name__=='__main__':fetch()
