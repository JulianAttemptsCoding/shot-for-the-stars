"""Overlapping PS1 cones to cover the inner 51 arcminutes."""
from pathlib import Path
import numpy as np
def fetch_ps(download,target):
    cols='objID,raMean,decMean,nDetections,'+','.join(t+'MeanPSFMag'+j for t in 'grizy' for j in ['', 'Err'])
    url='https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv'
    for j in range(9):
        # Eight cones at 0.6 degrees plus a central aperture
        a=j*np.pi/4
        r=.6 if j else 0
        params=dict(ra=19.3029569+r*np.cos(a)/np.cos(np.radians(68.1296113)),dec=68.1296113+r*np.sin(a),radius=.39 if j else .32,columns='['+cols+']',**{'nDetections.gte':4,'pagesize':100000})
        download(url,target/f'ps1_{j}.csv',params=params,allowed=[b'objID,'])
    cols='objID,raStack,decStack,primaryDetection,'+','.join(f'{b}PSFMag{suffix}' for b in 'grizy' for suffix in ['', 'Err'])
    params=dict(ra=19.3029569,dec=68.1296113,radius=.12,columns='['+cols+']',pagesize=100000)
    download('https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/stack.csv',target/'stack.csv',params=params,allowed=[b'objID,'])
