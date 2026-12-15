from pathlib import Path
import requests,pandas as pd,numpy as np,pyarrow.parquet as pq,hashlib,concurrent.futures as cf
root=Path('dr4');root.mkdir(exist_ok=True)
base='https://cdn.gea.esac.esa.int/Gaia/gdr4/'
def region(s):
 p=int(s)>>35
 return '0123456789AB'[p>>24]+np.base_repr(p%2**24,4).zfill(12)
def file(tab,path,size=None):
 q=root/(tab.split('/')[-1]+'_'+path.split('/')[-1] if path.startswith('_') else path.split('/')[-1])
 if not q.exists():
  r=requests.get(base+tab+'/'+path,timeout=100);r.raise_for_status()
  if size is not None:assert len(r.content)==size,(len(r.content),size)
  q.write_bytes(r.content)
 return q
def lookup(tab,code):
 fs=file(tab,'_data_file_sizes.txt').read_text().splitlines()
 return [(l.split()[0][2:],int(l.split()[1])) for l in fs if code.startswith(l.split('region=')[1].split('/')[0])]
