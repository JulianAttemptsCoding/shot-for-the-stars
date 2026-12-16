"""Additional literature tables and local rotation controls."""
from west import root,folder
import requests
from concurrent.futures import ThreadPoolExecutor
catalogues=['J/ApJS/280/28','J/ApJS/264/8','J/AJ/169/326','J/A+A/714/A274','J/AJ/170/288','J/A+A/704/A167','J/A+A/711/A67','J/A+A/706/A62','J/A+A/711/A215','J/A+A/713/A82','J/A+A/711/A138','J/A+A/707/A241']
catalogues+=['B/vsx/vsx','II/366/catv2021','J/ApJS/249/18/table2','I/358/vclassre']
def fetch(name):
    if name=='rot':
        path=folder/'rot_local.csv'
        if path.exists():return
        query="""SELECT TOP 30000 g.source_id,r.best_rotation_period,r.best_rotation_period_fap,r.num_valid_segments,r.mean_fit_amplitude
        FROM gaiadr4.gaia_source AS g JOIN gaiadr4.vari_rotation_modulation AS r ON g.source_id=r.source_id
        WHERE 1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',20.44,57.34,.82))
        AND g.pmra BETWEEN -1.65 AND -.65 AND g.pmdec BETWEEN -1.64 AND -.64
        AND g.phot_g_mean_mag<20.5 AND g.ruwe<1.45"""
        r=requests.get('https://gea.esac.esa.int/tap-server/tap/sync',params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query),timeout=240)
        r.raise_for_status()
        assert r.content.startswith(b'source_id')
    else:
        path=folder/('lit_'+name.replace('/','_')+'.tsv')
        if path.exists():return
        r=requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',params={'-source':name,'-c':'20.44 +57.34','-c.rm':32,'-out.max':20000,'-out.add':'_RAJ,_DEJ'},timeout=90)
        r.raise_for_status()
        assert '#Name: '+name in r.text and 'error=' not in r.text.lower(),r.text[-180:]
    path.write_bytes(r.content)
    print(name,len(r.content),flush=True)
if __name__=='__main__':
    with ThreadPoolExecutor(3) as pool:list(pool.map(fetch,['rot']+catalogues))
