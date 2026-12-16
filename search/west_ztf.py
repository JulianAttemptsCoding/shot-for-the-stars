"""Independent ZTF light curves around Gaia positions."""
from west import root,folder
from concurrent.futures import ThreadPoolExecutor
import requests,pandas as pd

def fetch(t):
    path=folder/f'ztf_{t.source_id}.csv'
    if path.exists():return
    r=requests.get('https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves',params={'POS':f'CIRCLE {t.ra:.8f} {t.dec:.8f} 0.00030','FORMAT':'CSV'},timeout=100)
    r.raise_for_status()
    if 'mjd' not in r.text[:1000].lower():
        print(t.source_id,'missing',r.text[:100],flush=True)
        return
    path.write_bytes(r.content)
    print(t.source_id,len(r.content),flush=True)

if __name__=='__main__':
    t=pd.read_csv(root/'west_shortlist.csv')
    with ThreadPoolExecutor(2) as pool:list(pool.map(fetch,t.itertuples()))
