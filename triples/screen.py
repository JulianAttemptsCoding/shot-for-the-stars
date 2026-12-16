from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import requests
import pandas as pd
import numpy as np

ROOT=Path(__file__).resolve().parent
CACHE=ROOT.parent/'search/groups'
GAIA='https://gea.esac.esa.int/tap-server/tap/sync'
SIMBAD='https://simbad.harvard.edu/simbad/sim-tap/sync'

CACHE.mkdir(exist_ok=True,parents=True)
def get(n):
 f=CACHE/('jul_'+n+'.txt')
 if not f.exists():
  r=requests.get('https://www.astro.gsu.edu/wds/Webtextfiles/'+n+'.txt',timeout=45);r.raise_for_status();f.write_bytes(r.content)
 print(n,f.stat().st_size,f.read_bytes()[:140],flush=True)
list(ThreadPoolExecutor(3).map(get,['wdsnewref']+['wdsnewerweb'+str(i) for i in range(1,5)]))
t=pd.read_csv(ROOT/'targets.csv')
def one(i):
 part=t.iloc[i:i+20]
 c=' OR '.join([f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{x.ra:.7f},{x.dec:.7f},0.009))" for x in part.itertuples()])
 q="SELECT source_id,ra,dec,phot_g_mean_mag,parallax,parallax_error,pmra,pmdec,pmra_error,pmdec_error,ruwe,bp_rp,radial_velocity,radial_velocity_error FROM gaiadr4.gaia_source WHERE phot_g_mean_mag<18 AND ("+c+")"
 f=CACHE/f'jul_wide{i}.csv'
 if f.exists():return
 r=requests.get(GAIA,params=dict(request='doQuery',lang='ADQL',format='csv',query=q),timeout=55)
 if r.ok and r.text.startswith('source_id'):f.write_bytes(r.content)
 else:print(r.status_code,r.text[:175],flush=True)

list(ThreadPoolExecutor(4).map(one,range(0,len(t),20)))
from astropy.coordinates import SkyCoord
d=pd.concat([pd.read_csv(f) for f in CACHE.glob('jul_wide*.csv')]).drop_duplicates('source_id').set_index('source_id')
a=d[d.index.isin(t.source_id)]
from astropy.coordinates import search_around_sky
import astropy.units as u
i,j,sep,_=search_around_sky(SkyCoord(a.ra,a.dec,unit='deg'),SkyCoord(d.ra,d.dec,unit='deg'),33*u.arcsec)
x=a.iloc[i].reset_index(); y=d.iloc[j].reset_index()
z=pd.DataFrame(dict(id1=x.source_id,id2=y.source_id,sep=sep.arcsec,G=x.phot_g_mean_mag,g=y.phot_g_mean_mag,pl=x.parallax,p2=y.parallax,pm=np.hypot(x.pmra,x.pmdec),dp=np.hypot(x.pmra-y.pmra,x.pmdec-y.pmdec),sig=abs(x.parallax-y.parallax)/np.hypot(x.parallax_error,y.parallax_error),ru=x.ruwe,r2=y.ruwe))
z=z[(z.sep>.3)&(z.sig<4)&(z.dp<1.3)&(z.pl>.25)&(z.pm>2)]
print(len(a),len(z))
z=z.sort_values('dp')
ids=sorted(set(z.id1)|set(z.id2))
def drget(ids):
 q="select source_id,ra,dec,parallax,parallax_error,pmra,pmdec,ruwe,phot_g_mean_mag from gaiadr3.gaia_source where source_id in ("+','.join(map(str,ids))+")"
 r=requests.get(GAIA,params=dict(request='doQuery',lang='ADQL',format='csv',query=q),timeout=60)
 r.raise_for_status()
 import io
 return pd.read_csv(io.BytesIO(r.content))
p=pd.concat([drget(ids[i:i+140]) for i in range(0,len(ids),140)])
p.to_csv(CACHE/'jul_dr3.csv',index=False)
p=p.set_index('source_id')
z['dr3']=z.id1.map(p.parallax).notna()&z.id2.map(p.parallax).notna()
lines=[l for f in CACHE.glob('jul_wdsnewerweb*') for l in f.read_text(encoding='latin1').splitlines() if l[:5].isdigit() and l[6:10].isdigit()]
w=SkyCoord([15*(int(l[:2])+int(l[2:5])/600) for l in lines],[(1 if l[5]=='+' else -1)*(int(l[6:8])+int(l[8:10])/60) for l in lines],unit='deg')
z['ra']=z.id1.map(d.ra);z['dec']=z.id1.map(d.dec)
k,dd,_=SkyCoord(z.ra,z.dec,unit='deg').match_to_catalog_sky(w)
z['wds']=dd.arcsec
z['v']=4.74*z.dp/z.pl
z['au']=z.sep*1000/z.pl
z['mass']=z.au*z.v**2/1774
z.to_csv(CACHE/'jul_result.csv',index=False)
z=z[(z.wds>110)&(z.mass<5)&(z.sep>.9)&(z.ru<1.6)&(z.r2<1.6)]
def prior(a):
 f=CACHE/f'julcheck{a.id1}.tsv'
 if f.exists():return
 cats='B/wds/wds,J/MNRAS/506/2269/catalog,IV/39/tic82,B/vsx/vsx'
 r=requests.get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",params={'-source':cats,'-c':f'{a.ra:.7f} {a.dec:+.7f}','-c.rs':45,'-out.max':100,'-out.add':'_r'},timeout=35)
 if r.ok and '#Name: IV/39/tic82' in r.text:f.write_bytes(r.content)
list(ThreadPoolExecutor(3).map(prior,z.itertuples()))
def table(s,name):
 for b in s.split('#Table')[1:]:
  if '#Name: '+name+'\n' in b:
   return [l for l in b.splitlines() if l and not l.startswith('#')][4:]
 raise ValueError(name)
def readp(a):
 s=(CACHE/f'julcheck{a.id1}.tsv').read_text(encoding='utf8')
 return len(table(s,'B/wds/wds')),len(table(s,'J/MNRAS/506/2269/catalog'))
z['prior']=[str(readp(a)) for a in z.itertuples()]
print(z.prior.value_counts())
z=z[z.prior=='(0, 0)']
def wd(a):
 f=CACHE/f'jul_sup{a.id1}.dat'
 if f.exists():return
 url='https://www.astro.gsu.edu/wds/Supplement/wdss_summ.txt'
 def read(i,j):
  r=requests.get(url,headers={'Range':f'bytes={161*i}-{161*j-1}'},timeout=25)
  assert r.status_code==206 and len(r.content)==161*(j-i)
  return r.content
 def ra(l):
  return (int(l[:2])+int(l[2:4])/60+int(l[4:7])/36000)*15
 lo,hi=0,785523830//161
 for _ in range(16):
  if hi-lo<8000:break
  mid=(lo+hi)//2
  if ra(read(mid,mid+1))<a.ra:lo=mid
  else:hi=mid
 for n in [2000,10000,40000]:
  b=read(max(0,lo-n),min(785523830//161,hi+n))
  l=b.splitlines()
  if ra(l[0])<a.ra-.12 and ra(l[-1])>a.ra+.12:
   f.write_bytes(b);return
 print('check',a.id1)
def safe(a):
 try:wd(a)
 except Exception as e: print(a.id1,str(e)[:55])
list(ThreadPoolExecutor(3).map(safe,z.sort_values('g').itertuples()))
def detail(a):
 jobs=[('cat','https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',{'-source':'II/246/out,I/322A/out,I/345/gaia2,II/349/ps1,II/379/smssdr4','-c':f'{a.ra:.7f} {a.dec:+.7f}','-c.rs':22,'-out.max':150,'-out.add':'_r'}),('ref',SIMBAD,dict(request='doQuery',lang='ADQL',format='csv',query=f"select b.main_id,b.otype,b.ra,b.dec,r.bibcode,r.title from basic b left outer join has_ref h on b.oid=h.oidref left outer join ref r on r.oidbib=h.oidbibref where 1=contains(point('ICRS',b.ra,b.dec),circle('ICRS',{a.ra},{a.dec},0.006))"))]
 for name,u,pms in jobs:
  f=CACHE/f'jul{name}{a.id1}.txt'
  if f.exists():continue
  try:
   r=requests.get(u,params=pms,timeout=35);r.raise_for_status();f.write_bytes(r.content)
  except Exception as e:print(str(e)[:50])
list(ThreadPoolExecutor(3).map(detail,z.itertuples()))
ids=','.join(map(str,list(z.id1)+list(z.id2)))
for dr in ['gaiadr4','gaiadr3']:
 r=requests.get(GAIA,params=dict(request='doQuery',lang='ADQL',format='csv',query=f'select * from {dr}.nss_two_body_orbit where source_id in ({ids})'),timeout=50)
 r.raise_for_status();(CACHE/f'jul_{dr}.csv').write_bytes(r.content)

def fields(a):
 f=CACHE/f'julfield{a.id1}.csv'
 if f.exists():return
 q=f'''SELECT source_id,ra,dec,phot_g_mean_mag,parallax,parallax_error,pmra,pmdec,pmra_error,pmdec_error,ruwe FROM gaiadr4.gaia_source WHERE phot_g_mean_mag<18 AND 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{a.ra:.8f},{a.dec:.8f},0.20))'''
 r=requests.get(GAIA,params=dict(request='doQuery',lang='ADQL',format='csv',query=q),timeout=90)
 r.raise_for_status()
 if r.text.startswith('source_id'):f.write_bytes(r.content)
for a in z.itertuples():
 try:fields(a)
 except requests.RequestException as err:print(a.id1,err)

for code in ['JUL','STF']:
 r=requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',params={'-source':'B/wds/wds','Disc':code+'*','-out.max':4},timeout=30)
 r.raise_for_status()
 (CACHE/f'jul_{code}.txt').write_bytes(r.content)
a=z[z.id1==3033874742246494848].iloc[0]
r=requests.get('https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv',params={'ra':a.ra,'dec':a.dec,'radius':.006,'nDetections.gte':4,'columns':'[objID,raMean,decMean,nDetections,gMeanPSFMag,rMeanPSFMag,iMeanPSFMag,zMeanPSFMag,yMeanPSFMag]'},timeout=35)
r.raise_for_status()
(CACHE/'julps3033874742246494848.csv').write_bytes(r.content)
