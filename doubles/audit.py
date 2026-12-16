"""Independent catalog and speed audit for the six proposed pairings."""
from pathlib import Path
import requests,pandas as pd,io
from concurrent.futures import ThreadPoolExecutor
ids=','.join(pd.read_csv('cache/stars.csv',dtype=str).source_id)
def tap(q):
 r=requests.get("https://gea.esac.esa.int/tap-server/tap/sync",params=dict(request='doQuery',lang='ADQL',format='csv',query=q),timeout=45);r.raise_for_status();return pd.read_csv(io.BytesIO(r.content))

def query(n):
 q=f"SELECT * FROM gaiadr4.nss_{n} WHERE source_id IN ({ids})"
 try:
  d=tap(q)
  d.to_csv("cache/recheck_"+n+".csv",index=False,lineterminator='\n')
  print(n,len(d),d.filter(regex='^source_id|related_sources|^solution_type|pair_type').to_string(index=False)[:620],flush=True)
 except Exception: raise

def extra(n):
 cols=tap(f"SELECT column_name FROM TAP_SCHEMA.columns WHERE table_name='gaiadr4.{n}'").column_name
 where=' OR '.join(f'{c} IN ({ids})' for c in cols if c.startswith('source_id'))
 assert where
 d=tap(f'SELECT * FROM gaiadr4.{n} WHERE '+where)
 d.to_csv('cache/recheck_'+n+'.csv',index=False,lineterminator='\n')
 print(n,len(d),d.filter(regex='source_id|separation').head(12).to_string(index=False),flush=True)

import sys
import re
import math

if '--refresh' in sys.argv:
 with ThreadPoolExecutor(3) as pool:
  list(pool.map(query,['multiplicity','resolved_pair','resolved_pair_supp','multiple_orbits','multiple_orbits_supp','masses','two_body_orbit_supp']))
  list(pool.map(extra,['gbms_multiples','optical_pair','resolved_pair_orbit']))

def pairs(n):
 d=pd.read_csv(f'cache/recheck_{n}.csv',dtype=str)
 if n=='multiplicity':
  return {frozenset((a.source_id,v)) for a in d.itertuples() for v in re.findall(r'\d+',a.related_sources)}
 keys=[c for c in d if c.startswith('source_id')]
 assert len(keys)==2
 return {frozenset(row) for row in d[keys].itertuples(index=False,name=None)}

indexed={n:pairs(n) for n in ['multiplicity','resolved_pair','resolved_pair_supp','gbms_multiples','optical_pair','resolved_pair_orbit']}
results=[]
for a in pd.read_csv('pairs.csv').itertuples():
 hits=[n for n,s in indexed.items() if frozenset((str(a.A),str(a.B))) in s]
 # At projected separation and the adopted mass, radial motion must fit the remaining speed budget.
 limit=math.sqrt(max(0,a.vesc**2-a.vt**2))
 v=math.hypot(a.vt,a.drv)
 status='prior Gaia link' if hits else 'radial tension' if v>a.vesc else 'candidate'
 results.append(dict(field=a.wds,A=a.A,B=a.B,gaia_links='|'.join(hits),vt=a.vt,
  drv=a.drv,drv_sigma=a.edrv,nominal_speed=v,projected_escape=a.vesc,
  max_abs_drv=limit,assessment=status))
out=pd.DataFrame(results)
out.to_csv('audit.csv',index=False,lineterminator='\n',float_format='%.5f')
print(out[['field','gaia_links','assessment']].to_string(index=False))
if '--refresh' not in sys.argv:
 assert out.assessment.tolist()==['candidate','prior Gaia link','radial tension','candidate','prior Gaia link','prior Gaia link']
 assert len(indexed['resolved_pair'])==2 and len(indexed['optical_pair'])==4
 assert not indexed['resolved_pair'] & indexed['optical_pair']
