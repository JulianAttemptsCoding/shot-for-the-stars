"""Target aliases and local three-dimensional astrometric neighborhoods in Gaia DR4."""
from gaia_export import get,ROOT
import numpy as np
import pandas as pd
import time,io,requests,hashlib
from pathlib import Path

FOLDER=ROOT/'neighborhoods'
FOLDER.mkdir(exist_ok=True)
def fetch(name,query):
    path=FOLDER/f'{name}.csv'
    adql=path.with_suffix('.adql')
    if not (path.exists() and adql.exists() and adql.read_text()==query):
        r=requests.post('https://gea.esac.esa.int/tap-server/tap/sync',
          data=dict(LANG='ADQL',QUERY=query,FORMAT='csv',REQUEST='doQuery',MAXREC=80000),timeout=125)
        if not r.ok or b'<?xml' in r.content[:50] or b'html>' in r.content[:50]:
            raise RuntimeError(r.text[:250])
        frame=pd.read_csv(io.BytesIO(r.content),dtype=str)
        assert len(frame)<80000
        adql.write_text(query)
        path.write_bytes(r.content)
        print(name,len(frame),flush=True)
    return pd.read_csv(path,dtype=str)

def tables(ids):
    text='('+','.join(ids)+')'
    for base,clause in [
        ('dr3_neighbourhood','source_id IN '+text),
        ('nss_multiplicity','source_id IN '+text),
        ('nss_resolved_pair','source_id IN '+text+' OR source_id_secondary IN '+text),
        ('optical_pair','source_id IN '+text+' OR source_id_secondary IN '+text),
        ('nss_masses','source_id IN '+text)]:
        try:
            fetch(base,'SELECT * FROM gaiadr4.'+base+' WHERE '+clause)
        except Exception as e:
            print(base,str(e)[:210],flush=True)

def field(i,s,d):
    stars=d.loc[[s.source1,s.source2]]
    a=stars.mean(numeric_only=True)
    q=f"""SELECT g.source_id,g.ra,g.dec,g.parallax,g.parallax_error,g.pmra,g.pmdec,g.pmra_error,g.pmdec_error,
g.phot_g_mean_mag,g.ruwe,g.bp_rp,g.radial_velocity,g.radial_velocity_error
FROM gaiadr4.gaia_source g WHERE 1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',{a.ra:.8f},{a.dec:.8f},1.0))
AND g.parallax BETWEEN {a.parallax-.6:.6f} AND {a.parallax+.6:.6f} AND g.parallax_over_error>5
AND g.pmra BETWEEN {a.pmra-6:.6f} AND {a.pmra+6:.6f}
AND g.pmdec BETWEEN {a.pmdec-6:.6f} AND {a.pmdec+6:.6f}
AND g.phot_g_mean_mag<20"""
    return fetch(f'field{i}',q)

def main():
    sample=pd.read_csv(ROOT/'prior_screen.csv',dtype={'source1':str,'source2':str})
    ids=sample.source1.to_list()+sample.source2.to_list()
    tables(ids)
    d=get().set_index('source_id')
    for i in [12,28,15]:
        try:
            field(i,sample.loc[i],d)
        except Exception as e:
            print('field',i,str(e)[:175],flush=True)

if __name__=='__main__':
    main()
