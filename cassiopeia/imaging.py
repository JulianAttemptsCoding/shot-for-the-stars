from pathlib import Path
import requests
import pandas as pd
import io
from concurrent.futures import ThreadPoolExecutor
root=Path(__file__).resolve().parent
out=root/'results'
data=root/'data'
def cutouts():
    stars=pd.read_csv(out/'pair_candidates.csv')
    def retrieve(record):
        i,p=record
        prefix='https://ps1images.stsci.edu/cgi-bin/'
        if all((data/f'cut{i}{b}.fits').exists() for b in 'riz'):return
        response=requests.get(prefix+'ps1filenames.py',params=dict(ra=p.ra,dec=p.dec,filters='riz',type='stack'),timeout=60)
        response.raise_for_status()
        files=pd.read_csv(io.BytesIO(response.content),sep=r'\s+')
        for band in 'riz':
            path=data/f'cut{i}{band}.fits'
            if path.exists():continue
            name=files.loc[(files['filter']==band)&(files.badflag==0),'filename'].iloc[0]
            r=requests.get(prefix+'fitscut.cgi',params=dict(ra=p.ra,dec=p.dec,red=name,size=400,format='fits'),timeout=100)
            r.raise_for_status()
            if not r.content.startswith(b'SIMPLE'):raise ValueError(r.content[:96])
            path.write_bytes(r.content)
    with ThreadPoolExecutor(2) as pool:list(pool.map(retrieve,stars.iterrows()))
