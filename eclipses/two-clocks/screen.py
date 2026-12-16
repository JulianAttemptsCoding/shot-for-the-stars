from analysis import CACHE, write
import pandas as pd,numpy as np
d=pd.read_csv(CACHE/'sb1fresh.csv');m=pd.read_csv(CACHE/'alias_check_mor_systems-table.csv',dtype=str)
t=pd.concat([pd.read_csv(f) for f in CACHE.glob('priority_sing*.csv')])
x=d.merge(t)
x['diff']=np.maximum(abs(x.range_mag_bp/x.range_mag_g_fov-1),abs(x.range_mag_rp/x.range_mag_g_fov-1))
s=x[~x.source_id.astype(str).isin(m.gaia_dr3_source_id)&(x.phot_variable_best_class!='ECL')&(x['diff']<.25)&(x.ruwe<1.4)&(x.phot_g_mean_mag<13.3)&(x.phot_g_mean_mag>10)&(x.period>3)].copy()
s['score']=s.skewness_mag_g_fov*np.minimum(.27,s.range_mag_g_fov)/(1+3*s['diff'])
s=s.sort_values('score',ascending=False)

import io, requests
v='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
cats='IV/39/tic82,B/vsx/vsx,J/ApJS/279/50,J/A+A/691/A242/obaf-eb1,J/ApJS/258/16,II/366,J/AJ/156/241,J/MNRAS/517/2190,B/gcvs/gcvs_cat,I/358/vclassre'
def prior(a):
 key=a.source_id
 path=CACHE/f'fs_{key}.tsv'
 if not path.exists():
  r=requests.get(v,params={'-source':cats,'-c':f'{a.ra:.7f} {a.dec:+.7f}','-c.rs':12,'-out.max':60},timeout=32)
  r.raise_for_status()
  if '#Name: IV/39/tic82' not in r.text or 'no connection' in r.text:raise ValueError('mirror')
  path.write_bytes(r.content)
 blocks=path.read_text(encoding='utf8').split('#Table')[1:]
 hits={}
 for b in blocks:
  name=b.split('#Name: ')[1].splitlines()[0]
  lines=[x for x in b.splitlines() if x and not x.startswith('#')][1:]
  if len(lines)>3:
   hits[name]=pd.read_csv(io.StringIO('\n'.join(lines[:1]+lines[3:])),sep='\t',dtype=str)
 tic=hits.pop('IV/39/tic82',None)
 if tic is None:return key,'no TIC'
 j=np.hypot((tic.RAJ2000.astype(float)-a.ra)*np.cos(np.radians(a.dec)),tic.DEJ2000.astype(float)-a.dec).argmin()
 target=tic.iloc[j].TIC.strip()
 return key,target,'MOR' if target in m.tic.values else '-',list(hits),len(blocks)

extra=x[x.phot_variable_best_class.isna() & ~x.source_id.isin(s.source_id)&~x.source_id.astype(str).isin(m.gaia_dr3_source_id)&(x.period>1.5)&(x.phot_g_mean_mag<13.6)&(x['diff']<.6)]
s=pd.concat([s,extra])
rows=[]
for a in s[s.phot_variable_best_class.isna()].itertuples():
 result=prior(a)
 if len(result)!=5:continue
 key,tic,mor,hits,n=result
 rows.append(dict(source_id=key,tic=tic,ra=a.ra,dec=a.dec,period=a.period,mor=mor,tables=n,hits='|'.join(hits)))
out=pd.DataFrame(rows)
print(out.tables.value_counts(),out[(out.mor=='-')&(out.hits=='')])
write(out,'screen')
