import pandas as pd,numpy as np
from scipy.spatial import cKDTree
from groups import dir
def bases(a,b):
 a,b=np.radians(a),np.radians(b)
 x=np.c_[np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)]
 e=np.c_[-np.sin(a),np.cos(a),0*b]
 return x,e,np.cross(x,e)
cat=pd.read_csv('../auriga/data/ucc.csv')
unit=bases(cat.RA_ICRS,cat.DE_ICRS)[0]
dist=cat.dist_plx_pc.fillna(cat.dist*1000).fillna(1e6).values
