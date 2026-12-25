"""List every light-curve product MAST holds for each target (CAOM) -> LOC/holdings.csv"""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import warnings; warnings.filterwarnings('ignore')
import pandas as pd
from concurrent.futures import ThreadPoolExecutor
from astroquery.mast import Observations
from phot_config import T,LOC
os.makedirs(LOC,exist_ok=True)
def one(k):
    c=T[k]; out=[]
    names=[f"kplr{c['kic']:09d}"] if c.get('kic') else [str(c['tic'])]
    for n in names:
        for a in range(3):
            try:
                o=Observations.query_criteria(target_name=n) ; break
            except Exception as e: o=None; err=e
        if o is None: print(k,'failed',err); continue
        d=o['obsid','obs_collection','provenance_name','target_name','dataproduct_type','sequence_number','t_exptime','t_min','t_max','dataURL','filters'].to_pandas(); d.insert(0,'sys',k); out.append(d)
    return pd.concat(out) if out else None
with ThreadPoolExecutor(3) as ex: R=[r for r in ex.map(one,T) if r is not None]
d=pd.concat(R); d.to_csv(LOC+'/holdings.csv',index=False)
for k,g in d.groupby('sys',sort=False):
    print('==',k)
    for (p,e,t),h in g.groupby(['provenance_name','t_exptime','dataproduct_type']): print('  ',p,e,t,'n',len(h),'sectors',sorted(set(int(x) for x in h.sequence_number.dropna())))
