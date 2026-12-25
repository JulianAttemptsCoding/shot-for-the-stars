"""Shrink the public per-brick tables of DR9-north, DR10-south and DR11-south to the columns needed here (SCRATCH/dwarfs/bricks/*.fits.gz -> bricks.npz)."""
import numpy as np,sys
from astropy.io import fits
D=sys.argv[1]
o={}
for k in ('dr9n','dr10s','dr11s'):
    with fits.open(f'{D}/{k}.fits.gz') as h:
        t=h[1].data
        if k=='dr11s': print(t.columns.names)
        for c in ('ra','dec','nexp_g','nexp_r','nexp_i','nexp_z','galdepth_g','galdepth_r','galdepth_z','ebv','psfsize_g','psfsize_r'):
            if c in t.columns.names: o[f'{k}_{c}']=np.asarray(t[c],dtype=np.float32 if c not in('ra','dec') else float)
        o[f'{k}_name']=np.asarray(t['brickname'])
        print(k,len(t))
np.savez(f'{D}/bricks.npz',**o)
