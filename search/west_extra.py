from west import folder,root
import requests
def fetch():
    f=folder/'repeat3.csv'
    if not f.exists():
        query="""SELECT TOP 130000 source_id,ra,dec,pmra,pmdec,parallax,pmra_error,pmdec_error,parallax_error,phot_g_mean_mag,bp_rp,ruwe
        FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',20.44,57.34,.82))
        AND pmra BETWEEN -2.25 AND -0.05 AND pmdec BETWEEN -2.25 AND -0.05
        AND parallax BETWEEN -0.27 AND 0.83 AND phot_g_mean_mag<20.5 AND ruwe<1.45"""
        r=requests.get('https://gea.esac.esa.int/tap-server/tap/sync',params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query),timeout=150)
        r.raise_for_status()
        assert r.content.startswith(b'source_id')
        f.write_bytes(r.content)
    f=folder/'aj171.tsv'
    if not f.exists():
        r=requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',params={'-source':'J/AJ/171/24/table2','-out.max':1000,'-out.add':'_RAJ,_DEJ'},timeout=90)
        r.raise_for_status()
        assert '#Column' in r.text
        f.write_bytes(r.content)
if __name__=='__main__':fetch()
