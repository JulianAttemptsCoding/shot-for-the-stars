"""Fetch public inputs for the Auriga check. Run from a fresh checkout."""
from pathlib import Path
import requests, gzip, time, shutil, subprocess, sys
import pandas as pd

base=Path(__file__).resolve().parent
data=base/'auriga'/'data'
def download(url, dest, params=None, allowed=None):
    if dest.exists(): return
    for attempt in range(3):
        try:
            r=requests.get(url,params=params,timeout=160)
            r.raise_for_status()
            if allowed and not any(r.content.startswith(item) for item in allowed):
                raise ValueError('Unexpected response from '+url)
            dest.write_bytes(r.content)
            print('Retrieved',dest.name,flush=True)
            return
        except (requests.RequestException,ValueError):
            if attempt==2:raise
            time.sleep(5*(attempt+1))

def fetch_auriga():
    ucc=data/'ucc.csv'
    if not ucc.exists():
        download('https://ucc.ar/assets/clusters_26061511.csv.gz',data/'ucc.csv.gz',allowed=[b'\x1f\x8b'])
        ucc.write_bytes(gzip.decompress((data/'ucc.csv.gz').read_bytes()))
    download('https://zenodo.org/api/records/19051090/files/hunt24.csv/content',data/'hunt24.csv',allowed=[b'Name'])
    if not (data/'discovery.csv.gz').exists():
        subprocess.run([sys.executable,'streamg.py'],check=True,cwd=base/'search')
        with open(base/'search/groups/p01110_raw.csv','rb') as src, gzip.open(data/'discovery.csv.gz','wb') as dst:
            shutil.copyfileobj(src,dst)
    for p in sorted(data.glob('*.txt')):
        u='https://gea.esac.esa.int/tap-server/tap/sync'
        if p.stem.startswith('sim'):u='https://simbad.harvard.edu/simbad/sim-tap/sync'
        if p.stem.startswith('infra'):u='https://irsa.ipac.caltech.edu/TAP/sync'
        q=p.read_text(encoding='utf-8-sig')
        download(u,p.with_suffix('.csv'),dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q,MAXREC=200000),[b'ra,',b'source_id',b'postcard_url',b'product_url',b'designation',b'main_id',b'solution_id',b'"'])
    for obs in [43312021,254912247]:
        download(f'https://www.lamost.org/dr9/v1.1/spectrum/fits/{obs}',data/f'{obs}.fits',allowed=[b'SIMPLE',b'\x1f\x8b'])
if __name__=='__main__':
    fetch_auriga()
    subprocess.run([sys.executable,'cassiopeia/fetch_inputs.py'],check=True,cwd=base)
