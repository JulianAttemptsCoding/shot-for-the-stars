"""Retrieve only the data needed for TIC 170081245 and the Gaia screen."""
from concurrent.futures import ThreadPoolExecutor
from zipfile import ZipFile
import io
import requests
import pandas as pd
from measure import ROOT,CACHE,SECTORS

ID = 3037915310035746432
GAIA = 'https://gea.esac.esa.int/tap-server/tap/sync'
POS = dict(ra=121.11161,dec=-10.68624)


def jobs():
    queries = dict(harmonics=(ROOT/'screen.adql').read_text(),
                   alias_eb=f'select * from gaiadr4.vari_eclipsing_binary where source_id={ID}',
                   alias_orbit=f'select * from gaiadr4.nss_two_body_orbit where source_id={ID}',
                   alias_dr3orbit=f'select * from gaiadr3.nss_two_body_orbit where source_id={ID}',
                   alias_near="""select source_id,ra,dec,phot_g_mean_mag,bp_rp from gaiadr4.gaia_source
                   where 1=contains(point('ICRS',ra,dec),circle('ICRS',121.11161,-10.68624,0.03))
                   order by phot_g_mean_mag asc""")
    for name,q in queries.items():
        yield name+('.csv' if name=='harmonics' else ''),GAIA,dict(request='doQuery',lang='ADQL',format='csv',query=q)
    for i in SECTORS:
        yield f'alias_s{i}.zip','https://mast.stsci.edu/tesscut/api/v0.1/astrocut',dict(**POS,x=7,y=7,units='px',sector=i)
    yield 'alias_neo','https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query',dict(
        catalog='neowiser_p1bs_psd',spatial='Cone',radius=2.2,radunits='arcsec',
        objstr='121.11161 -10.68624',outfmt=1,
        selcols='mjd,ra,dec,w1mpro,w1sigmpro,w2mpro,w2sigmpro,qual_frame,cc_flags,ph_qual')


def get(job):
    name,url,params = job
    path = CACHE/name
    if path.exists():
        return
    r = requests.get(url,params=params,timeout=210)
    r.raise_for_status()
    if name.endswith('.zip'):
        with ZipFile(io.BytesIO(r.content)) as z:
            assert z.testzip() is None and any(x.endswith('.fits') for x in z.namelist())
    elif name=='alias_neo':
        assert b'neowiser_p1bs_psd' in r.content
    else:
        assert 'source_id' in pd.read_csv(io.BytesIO(r.content),nrows=1)
    path.write_bytes(r.content)


if __name__=='__main__':
    CACHE.mkdir(exist_ok=True)
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(get,jobs()))
