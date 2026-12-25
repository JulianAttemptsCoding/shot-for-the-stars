"""Download every light-curve file of the six targets from MAST (all pipelines) -> SCR/lc/<system>/ ; writes LOC/files.csv"""
import sys,os,time; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import warnings; warnings.filterwarnings('ignore')
import pandas as pd,requests
from concurrent.futures import ThreadPoolExecutor
from astroquery.mast import Observations
from phot_config import T,LOC,SCR
d=pd.read_csv(LOC+'/holdings.csv',dtype={'obsid':str})
def prods(a):
    k,ids=a
    for _ in range(4):
        try: p=Observations.get_product_list(ids); break
        except Exception as e: p=None; err=e; time.sleep(3)
    if p is None: print(k,'products failed',err); return None
    p=p.to_pandas(); p=p[[c for c in ('obsID','obs_collection','dataproduct_type','description','type','dataURI','productFilename','size','project') if c in p]]; p.insert(0,'sys',k); return p
J=[(k,list(g.obsid)[i:i+15]) for k,g in d.groupby('sys',sort=False) for i in range(0,len(g),15)]
with ThreadPoolExecutor(3) as ex: P=pd.concat([x for x in ex.map(prods,J) if x is not None])
P.to_csv(LOC+'/products.csv',index=False)
f=P.productFilename.str.lower()
want=(f.str.endswith('.fits')|f.str.endswith('.fits.gz')|f.str.endswith('.txt')|f.str.endswith('.csv')|f.str.endswith('.h5'))&~f.str.contains('_tp.fits|_tpf|-targ|targ.fits|lpd|spd|dvt|_tp_|cutout|_ffi_s.*image|dvs|dvm|dvr')
P=P[want&(P['size']<4e7)].drop_duplicates('dataURI'); print(len(P),'files, MB',P['size'].sum()/1e6)
def dl(r):
    o=f'{SCR}/lc/{r.sys}'; os.makedirs(o,exist_ok=True); fn=f'{o}/{r.productFilename}'
    if os.path.exists(fn) and os.path.getsize(fn)>1000: return fn,'have'
    for a in range(3):
        try:
            x=requests.get('https://mast.stsci.edu/api/v0.1/Download/file',params={'uri':r.dataURI},timeout=120)
            if x.status_code==200: open(fn,'wb').write(x.content); return fn,'ok'
            e=x.status_code
        except Exception as z: e=str(z)[:80]
        time.sleep(2)
    return fn,e
with ThreadPoolExecutor(4) as ex: R=list(ex.map(dl,P.itertuples()))
P['status']=[r[1] for r in R]; P['path']=[r[0] for r in R]; P.to_csv(LOC+'/files.csv',index=False)
print(P.groupby(['sys','project','status']).size().to_string())
