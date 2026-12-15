import prepare
from density import *
def test(f,rounds=15):
 d,sky=data(f)
 v=position(d,sky,.12,.19,.075)
 idx=d.source_id.isin(pd.read_csv(dir/'hit79793.csv').source_id)
 x=(d.ra.values-d.ra.mean())*np.cos(np.radians(d.dec.mean()))
 y=d.dec.values
 rng=np.random.default_rng(22401)
 out=[]
 for trial in range(rounds+1):
  a=v.copy()
  if trial:
   idc=np.floor((x+rng.uniform(0,.7))/.7)*500+np.floor((y+rng.uniform(0,.7))/.7)
   a[np.argsort(idc),:3]=v[np.argsort(idc+rng.random(len(d))),:3]
  # per star pre-screen, counts >=12, use faster sparse query
  tree=cKDTree(a)
  i,j=tree.query_pairs(1.42,output_type='ndarray').T
  N=np.bincount(i,minlength=len(a))+np.bincount(j,minlength=len(a))+1
  m=np.where(N>=12)[0]
  b=tree.query_ball_point(a[m],3.3,return_length=True)
  q=pd.DataFrame(dict(id=d.source_id.values[m],n=N[m],b=b,target=idx.values[m],trial=trial))
  if not trial:print(f,len(d),len(m),q[q.target][['n','b']].values.tolist(),flush=True)
  out.append(q)
 pd.concat(out).to_csv(dir/('perm'+f.name),index=False)
for f in [dir/'p01110_raw.csv',*sorted(dir.glob('p*grid*.csv'))]:
 if not (dir/('perm'+f.name)).exists():test(f)
