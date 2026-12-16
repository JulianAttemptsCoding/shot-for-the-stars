"""Targeted archive checks for a periodic source in the western peak."""
from west import root,folder
import pandas as pd,requests
from concurrent.futures import ThreadPoolExecutor
key=413410359093019520
source=pd.read_csv(root/'west_shortlist.csv').set_index('source_id').loc[key]
ra,dec=source.ra,source.dec
tables=['vari_summary','vari_classifier_result','vari_classifier_feature','vari_gvd_classifier_feature','vari_eclipsing_binary','vari_unsupervised','gaia_source']
def fetch(name):
    p=folder/('clock_'+name+'.csv')
    if p.exists():return
    if name=='ztf':
        url='https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves'
        params={'POS':f'CIRCLE {ra} {dec} 0.0035','FORMAT':'CSV'}
    elif name=='ps':
        url='https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detection.csv'
        params={'ra':ra,'dec':dec,'radius':.0035,'pagesize':10000}
    else:
        url='https://gea.esac.esa.int/tap-server/tap/sync'
        if name=='near':
            q=f"SELECT source_id,ra,dec,phot_g_mean_mag,bp_rp,phot_variable_flag,ruwe FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},.006))"
        else:q=f'SELECT * FROM gaiadr4.{name} WHERE source_id={key}'
        params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q)
    r=requests.get(url,params=params,timeout=150)
    r.raise_for_status()
    assert not r.content.lstrip().startswith(b'<')
    p.write_bytes(r.content)
    print(name,len(pd.read_csv(p)),flush=True)
if __name__=='__main__':
    with ThreadPoolExecutor(3) as pool:list(pool.map(fetch,['near','ztf','ps']+tables))
