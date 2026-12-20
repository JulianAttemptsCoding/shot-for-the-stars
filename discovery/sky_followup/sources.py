"""Small public catalogs for the ten exploratory mass candidates. Run from this folder."""
from pathlib import Path
import requests, time, json, io
import pandas as pd
import numpy as np
here = Path(__file__).resolve().parent
raw = here/'raw'
raw.mkdir(exist_ok=True)
sample=pd.read_csv(here.parent/'wide'/'mass_review.csv',dtype={'source_id':str})
ids=','.join(sample.source_id)
def get(path, url, params=None,*,cache=raw,timeout=45):
    path=cache/path
    q=requests.Request("GET",url,params=params).prepare().url
    log=path.with_name(path.name+'.url')
    if not path.exists():
        time.sleep(0.5)
        r=requests.get(url,params=params,timeout=timeout)
        r.raise_for_status()
        if r.content[:1000].lower().find(b'error:')!=-1 or len(r.content)<10: raise ValueError(r.text[:300])
        path.write_bytes(r.content)
    if log.exists(): assert q==log.read_text().strip()
    else: log.write_text(q+'\n')
    return path

def gaia(label,query):
    return get(label+'.csv','https://gea.esac.esa.int/tap-server/tap/sync',dict(REQUEST='doQuery',LANG='ADQL',format='csv',query=query))

def cone(row, label='catalogs', sources='IV/38/tic,B/vsx/vsx,V/133/kic', arcsec=12):
    return get(f'{label}{row.source_id}.tsv','https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',
          {'-source':sources,'-c':f'{row.ra:.8f} {row.dec:.8f}', '-c.rs':arcsec, '-out.add':'_r','-sort':'_r'})

def sectors(row):
    return json.loads(get('sec'+row.source_id+'.json','https://mast.stsci.edu/tesscut/api/v0.1/sector',
          dict(ra=row.ra,dec=row.dec)).read_bytes())['results']

if __name__=='__main__':
    gaia('classification',f'select * from gaiadr4.vari_classifier_result where source_id in ({ids})')
    gaia('eclipses',f'select * from gaiadr4.vari_eclipsing_binary where source_id in ({ids})')
    for idx in (3,1,0,2,4,5,7):
        star=sample.iloc[idx]
        for f in (cone,sectors):
            try:
                a=f(star)
                if f==cone: print('\n'.join(l.strip()[:190] for l in a.read_text().splitlines() if l.strip() and not l.startswith('#')))
                else: print(star.source_id,[s['sector'] for s in a])
            except Exception as e:
                print(idx,e)
