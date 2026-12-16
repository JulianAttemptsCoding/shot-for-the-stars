from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import requests
import pandas as pd
import numpy as np

ROOT=Path(__file__).resolve().parent
CACHE=ROOT.parent/'search/groups'
GAIA='https://gea.esac.esa.int/tap-server/tap/sync'
SIMBAD='https://simbad.cds.unistra.fr/simbad/sim-tap/sync'
from astropy.io import fits
import gzip,hashlib
CACHE.mkdir(exist_ok=True,parents=True)
url="https://zenodo.org/records/17957444/files/wide_binaries_5kpc.fits.gz"
info=requests.get('https://zenodo.org/api/records/17957444',timeout=30).json()
file=next(x for x in info['files'] if x['key']==url.split('/')[-1])
size=file['size']
def block(i):
 end=min(i+16000000,size)
 f=CACHE/f'julchunk{i}.bin'
 if f.exists() and f.stat().st_size==end-i:return f
 for _ in range(4):
  try:
   with requests.get(url,headers={'Range':f'bytes={i}-{end-1}'},stream=True,timeout=80) as r:
    if r.status_code!=206:continue
    data=r.content
    if len(data)==end-i:
     f.write_bytes(data)
     return f
  except requests.RequestException:pass
 raise ValueError(i)
dest=CACHE/'jul5.fits'
with ThreadPoolExecutor(6) as pool:
 files=list(pool.map(block,range(0,size,16000000)))
h=hashlib.md5()
with (CACHE/'jul5.fits.gz').open('wb') as out:
 for f in files:
  data=f.read_bytes()
  h.update(data)
  out.write(data)
assert file['checksum']=='md5:'+h.hexdigest()
with gzip.open(CACHE/'jul5.fits.gz','rb') as src,dest.open('wb') as out:
 while data:=src.read(4000000):
  out.write(data)
with fits.open(dest,memmap=True) as hdul:
 t=hdul[1].data
 ids=np.column_stack([t['source_id1'],t['source_id2']]).astype('int64')
 assert len(ids)==3286529 and (ids>0).all()
 np.save(CACHE/'jul5pairs.npy',ids)
print(file['checksum'],len(ids))
