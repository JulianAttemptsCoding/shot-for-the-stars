import numpy as np
from astropy.io import fits
from astropy.coordinates import SkyCoord
p=SkyCoord([118.03622990402523,118.03107464833856],[67.53328183112495,67.53363497392532],unit='deg')
with fits.open('search/groups/jul5.fits',memmap=True) as f:
 d=f[1].data
 for k in '12':
  for r in d[np.abs(d['dec'+k]-p[0].dec.deg)<0.0005]:
   ids=[k,str(3-int(k))]
   z=SkyCoord([r['ra'+i] for i in ids],[r['dec'+i] for i in ids],unit='deg')
   if z[0].separation(p[0]).arcsec<1:
    print(*[str(int(r['source_id'+i])) for i in ids],z.separation(p).arcsec,z[0].separation(z[1]).arcsec)
print('separation',p[0].separation(p[1]).arcsec,'3Msun escape',42.12*np.sqrt(3/2931.62))
