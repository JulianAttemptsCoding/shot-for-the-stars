"""Recover the candidate stars from the original 94,030-row search region."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
data=Path(__file__).resolve().parent/'data'
d=pd.read_csv(data/'discovery.csv.gz').dropna(subset=['pmra','pmdec','parallax']).reset_index(drop=True)
assert len(d)==94030
ra,dec=np.deg2rad([d.ra,d.dec])
xyz=np.c_[np.cos(ra)*np.cos(dec),np.sin(ra)*np.cos(dec),np.sin(dec)]
v=np.c_[np.degrees(xyz)/.12,d.pmra/.19,d.pmdec/.19,d.parallax/.075]
tree=cKDTree(v)
n=tree.query_ball_point(v,1.42,return_length=True)
used=np.zeros(len(v),bool)
seed=int(190644119280306048)
for k in np.argsort(-n):
    if n[k]<5:
        raise RuntimeError('Candidate was not recovered')
    if used[k]:
        continue
    p=v[k]
    for it in range(3):
        ix=tree.query_ball_point(p,1.42)
        p=np.median(v[ix],axis=0)
    used[tree.query_ball_point(p,2.)]=True
    if d.source_id.iloc[k]==seed:
        break
ix=np.flatnonzero(np.linalg.norm(v-p,axis=1)<1.43)
print('Members after recentering',len(ix))
assert set(d.source_id.iloc[ix])==set(pd.read_csv(data/'hit79793.csv').source_id)

