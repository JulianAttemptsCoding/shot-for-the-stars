import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from groups import dir

def bases(a,b):
 a,b=np.radians(a),np.radians(b)
 x=np.c_[np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)]
 e=np.c_[-np.sin(a),np.cos(a),0*b]
 return x,e,np.cross(x,e)

def stats(d,tag):
 d=d.dropna(subset=['pmra','pmdec']).reset_index(drop=True)
 r,e,n=bases(d.ra,d.dec);D=1000/d.parallax.values
 X=D[:,None]*r;V=(e*d.pmra.values[:,None]+n*d.pmdec.values[:,None])*D[:,None]*.00474047
 rv=d.radial_velocity.values;err=d.radial_velocity_error.values
 # collapse projected close pairs <0.1 pc, <6 pc depth, <3 km/s
 pairs=cKDTree(np.c_[X/6,V/3]).query_pairs(1.,output_type='ndarray')
 i,j=pairs.T
 h=np.linalg.norm(np.cross(r[i],X[j]),axis=1)<.1
 b=d.phot_g_mean_mag.to_numpy()
 drop=np.where(b[i[h]]<b[j[h]],j[h],i[h])
 keep=np.ones(len(d),bool);keep[drop]=False
 rng=np.random.default_rng(40)
 p=cKDTree(np.c_[X/12,V/1.6]).query_pairs(1.6,output_type='ndarray')
 i,j=p.T
 h=(np.linalg.norm(np.cross(r[i],X[j]),axis=1)<5)&(abs(D[i]-D[j])<12)&keep[i]&keep[j]
 i,j=i[h],j[h];x=np.r_[i,j];y=np.r_[j,i]
 # compare real positions to local rotations of position offsets: move each system independently ~10 pc in sky plane. Preserve 3D velocities in fixed frame.
 t=rng.uniform(0,2*np.pi,len(d))
 offsets=10*(e*np.cos(t[:,None])+n*np.sin(t[:,None]))
 def count(a,b,vec):
  dv=np.linalg.norm(np.cross((r[a]+r[b])/2,V[a]-V[b]),axis=1)
  close=np.linalg.norm(np.cross(r[a],vec[b]-vec[a]),axis=1)<5
  m=(dv<.85)&close
  return np.bincount(a[m],minlength=len(d))
 orig=count(x,y,X)
 hits=[]
 for k in np.where(orig>=4)[0]:
  hits.append((tag,d.source_id[k],orig[k]+1))
 ix,jx=cKDTree(np.c_[X/30,V/1.35]).query_pairs(1.35,output_type='ndarray').T
 h=keep[ix]&keep[jx]&(abs(D[ix]-D[jx])<12)
 a,b=ix[h],jx[h];a,b=np.r_[a,b],np.r_[b,a]
 orig=count(a,b,X)
 local=(np.linalg.norm(X-np.array([51.611,327.947,-55.104]),axis=1)<20)
 for rep in range(30):
  t=rng.uniform(0,2*np.pi,len(d))
  random=X+10*(e*np.cos(t[:,None])+n*np.sin(t[:,None]))
  trial=count(a,b,random)
  yield [np.sum(orig>=4),np.sum(trial>=4),np.sum(orig>=5),np.sum(trial>=5),np.sum(local&(orig>=4)),np.sum(local&(trial>=4))]
 pd.DataFrame(hits,columns=['region','source_id','N']).to_csv(dir/f'global{tag}.csv',index=False)
result=[]
for file in sorted(dir.glob('south??.csv')):
 d=pd.read_csv(file)
 arr=np.array(list(stats(d,file.stem)));result.append(arr)
 print(file.stem,arr.mean(0).round(2))
tot=np.sum(result,axis=0);print('total',tot.mean(0),tot.max(0))
np.save(dir/'null.npy',result)
z=pd.read_csv(dir/'globalsouth30.csv')
print(z[z.source_id.isin(pd.read_csv(dir/'seedsouth30_724.csv').source_id)])

