from ranges import *
from astropy.coordinates import SkyCoord
def reg(l,b):
 a=SkyCoord(l,b,unit='deg',frame='galactic').icrs
 z=np.sin(a.dec.rad);tt=a.ra.deg/90
 m=4096
 if abs(z)<=2./3:
  jp=int(m*(.5+tt-.75*z));jm=int(m*(.5+tt+.75*z));f=jp//m;g=jm//m
  face=(f|4) if f==g else (f if f<g else g+8)
  x=jm%m;y=m-1-jp%m
 else:
  t=int(tt);u=m*np.sqrt(3*(1-abs(z)))
  jp=min(m-1,int((tt-t)*u));jm=min(m-1,int((1+t-tt)*u))
  if z>0:face=t;x=m-1-jm;y=m-1-jp
  else:face=t+8;x=jp;y=jm
 return '0123456789AB'[face]+''.join(str(int(i)+2*int(j)) for i,j in zip(f'{x:012b}',f'{y:012b}'))
