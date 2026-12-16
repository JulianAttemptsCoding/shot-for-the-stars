"""Acceptance checks on the archived candidate. Run after review.py."""
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.coordinates import SkyCoord

ROOT=Path(__file__).resolve().parent
CACHE=ROOT.parent/'search/groups'
A,B=3033874742246494848,3033874742246495744
r=pd.read_csv(ROOT/'review.csv')
v=r[r.id1==A].iloc[0]
assert v.id2==B and not v.in5k and not v.any5k
assert r.in5k.sum()==3 and len(r)==10
assert v.usable_n==2122 and v.similar_n==0
assert abs(v.sep-v.sep2mass)<.1 and abs(v.pa-v.pa2mass)<.6
assert v.wdss>280 and v.pl_sigma<1 and v.dpm<.06
assert r.wdss.min()<2
f=pd.read_csv(CACHE/f'julfield{A}.csv').set_index('source_id')
d=f.loc[[A,B]].copy()
d.to_csv(ROOT/'astrometry.csv',lineterminator='\n')
a,b=d.loc[A],d.loc[B]
east=(b.ra-a.ra)*np.cos(np.deg2rad(a.dec))*3600
north=(b.dec-a.dec)*3600
assert abs(np.hypot(east,north)-v.sep)<.001
assert abs(np.degrees(np.arctan2(east,north))%360-v.pa)<.001
assert abs(v.vt-4.74*np.hypot(a.pmra-b.pmra,a.pmdec-b.pmdec)/a.parallax)<.0001
with fits.open(CACHE/'jul5.fits') as h:
 t=h[1].data
 for k in ['1','2']:
  x=(t['ra'+k].astype(float)-a.ra)*np.cos(np.deg2rad(a.dec))
  y=t['dec'+k].astype(float)-a.dec
  sep=np.hypot(x,y)*3600
  print('5 kpc column',k,'nearest arcsec',sep.min())
  assert sep.min()>15
ps=pd.read_csv(CACHE/f'julps{A}.csv')
delta=SkyCoord(ps.raMean,ps.decMean,unit='deg').separation(SkyCoord(b.ra,b.dec,unit='deg')).arcsec
print('PS1 separation',delta.min(),'detections',ps.nDetections.iloc[delta.argmin()])
assert delta.min()<.2
for name,expected in [('JUL',False),('STF',True)]:
 lines=(CACHE/f'jul_{name}.txt').read_text(encoding='utf8').splitlines()
 assert any(l[:5].isdigit() and name in l for l in lines)==expected
assert not any(l[10:13]=='JUL' for p in CACHE.glob('jul_wdsnewerweb*') for l in p.read_text(encoding='latin1').splitlines())
print('PASS')
