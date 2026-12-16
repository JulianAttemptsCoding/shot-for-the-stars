from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import requests
import pandas as pd
import numpy as np

ROOT=Path(__file__).resolve().parent
CACHE=ROOT.parent/'search/groups'
GAIA='https://gea.esac.esa.int/tap-server/tap/sync'
SIMBAD='https://simbad.cds.unistra.fr/simbad/sim-tap/sync'
from astropy.coordinates import SkyCoord
import astropy.units as u
d=pd.concat([pd.read_csv(f) for f in CACHE.glob('jul_wide*.csv')]).drop_duplicates('source_id').set_index('source_id')

z=pd.read_csv(CACHE/'jul_result.csv')
p=pd.read_csv(CACHE/'jul_dr3.csv').set_index('source_id')
for i in ['1','2']:
 z['sn'+i]=z['id'+i].map(p.parallax/p.parallax_error)
z['dp3']=np.hypot(z.id1.map(p.pmra)-z.id2.map(p.pmra),z.id1.map(p.pmdec)-z.id2.map(p.pmdec))
z['di3']=abs(z.id1.map(p.parallax)-z.id2.map(p.parallax))/np.hypot(z.id1.map(p.parallax_error),z.id2.map(p.parallax_error))
z=z[(z.wds>110)&(z.mass<5)&(z.sep>.9)&(z.ru<1.6)&(z.r2<1.6)]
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

def sky(t):
 return SkyCoord(t.ra,t.dec,unit='deg')

def geom(a,b):
 return sky(a).separation(sky(b)).arcsec,sky(a).position_angle(sky(b)).deg

def controls(a,b):
 f=CACHE/f'julfield{a.name}.csv'
 if not f.exists():return {}
 field=pd.read_csv(f).set_index('source_id')
 assert a.name in field.index and b.name in field.index
 r=sky(a).separation(sky(field)).arcsec
 ann=field[(r>33)&(r<720)]
 pm=np.hypot(ann.pmra-a.pmra,ann.pmdec-a.pmdec)
 pl=abs(ann.parallax-a.parallax)/np.hypot(ann.parallax_error,a.parallax_error)
 return dict(field_n=len(ann),usable_n=int((pl.notna()&pm.notna()).sum()),similar_n=int(((pl<4)&(pm<1.3)).sum()),tight_n=int(((pl<3)&(pm<.3)).sum()))

def twomass(a,b):
 s=(CACHE/f'julcat{a.name}.txt').read_text(encoding='utf8')
 lines=table(s,'II/246/out')
 if not lines:return {}
 cat=pd.DataFrame([l.split('\t')[1:4] for l in lines],columns=['ra','dec','name'])
 cat[['ra','dec']]=cat[['ra','dec']].astype(float)
 pos=sky(cat)
 i=sky(a).separation(pos).arcsec
 j=sky(b).separation(pos).arcsec
 if i.argmin()==j.argmin() or max(min(i),min(j))>1.5:return {}
 aa=cat.iloc[i.argmin()]
 bb=cat.iloc[j.argmin()]
 sep,pa=geom(aa,bb)
 return dict(mass1=aa['name'].strip(),mass2=bb['name'].strip(),sep2mass=sep,pa2mass=pa)

def supplemental(a):
 f=CACHE/f'jul_sup{a.name}.dat'
 def dist(l):
  ra=(int(l[:2])+int(l[2:4])/60+int(l[4:7])/36000)*15
  dec=(int(l[8:10])+int(l[10:12])/60+int(l[12:14])/3600)*(-1 if l[7]=='-' else 1)
  return np.hypot((ra-a.ra)*np.cos(np.deg2rad(a.dec)),dec-a.dec)*3600
 return min(map(dist,f.read_text(encoding='latin1').splitlines()))

orbits=pd.read_csv(CACHE/'jul_gaiadr4.csv').set_index('source_id')
pairs=np.load(CACHE/'jul5pairs.npy') if (CACHE/'jul5pairs.npy').exists() else None
if pairs is None:
 raise FileNotFoundError('Run index5.py to verify priority first')
assert np.isin(pairs,pd.read_csv(CACHE/'jul_result.csv').id1).any()
rows=[]
for r in z.itertuples():
 a,b=d.loc[r.id1],d.loc[r.id2]
 orb=orbits.loc[r.id1]
 sep,pa=geom(a,b)
 assert abs(sep-r.sep)<.001
 rv=abs(orb.center_of_mass_velocity-b.radial_velocity)
 err=np.hypot(orb.center_of_mass_velocity_error,b.radial_velocity_error)
 data=dict(id1=r.id1,id2=r.id2,ra=a.ra,dec=a.dec,period=orb.period,sep=sep,pa=pa,au=r.au,
           G=a.phot_g_mean_mag,g=b.phot_g_mean_mag,parallax=a.parallax,p2=b.parallax,
           pl_sigma=r.sig,dpm=r.dp,vt=r.v,rv_diff=rv,rv_error=err,wdss=supplemental(a),
           **controls(a,b),**twomass(a,b))
 if pairs is not None:
  data['in5k']=bool(((pairs.min(axis=1)==min(r.id1,r.id2))&(pairs.max(axis=1)==max(r.id1,r.id2))).any())
  data['any5k']=int(np.isin(pairs,[r.id1,r.id2]).any(axis=1).sum())
 rows.append(data)
out=pd.DataFrame(rows)
out.to_csv(ROOT/'review.csv',index=False,lineterminator='\n')
print(out[[k for k in ['id1','wdss','sep','sep2mass','pa','pa2mass','similar_n','tight_n','in5k','any5k'] if k in out]].round(2).to_string(index=False))
