from density import *
def check(f):
 d,r=data(f)
 v=position(d,r,.065,.15,.06)
 x=(d.ra.values-d.ra.mean())*np.cos(np.radians(d.dec.mean()))
 y=d.dec.values
 rng=np.random.default_rng(675)
 out=[]
 for trial in range(21):
  a=v.copy()
  if trial:
   ids=np.floor((x+rng.uniform(0,.6))/.6)*500+np.floor((y+rng.uniform(0,.6))/.6)
   a[np.argsort(ids),:3]=v[np.argsort(ids+rng.random(len(d))),:3]
  tree=cKDTree(a)
  i,j=tree.query_pairs(1.42,output_type='ndarray').T
  N=np.bincount(i,minlength=len(a))+np.bincount(j,minlength=len(a))+1
  m=np.where(N>=8)[0]
  b=tree.query_ball_point(a[m],3.3,return_length=True)
  mdf=pd.DataFrame(dict(source_id=d.source_id.to_numpy()[m],n=N[m],total=b,trial=trial))
  out.append(mdf)
 pd.concat(out).to_csv(dir/('null_'+f.name),index=False)
if __name__=='__main__':
 for f in sorted(dir.glob('outer*_*.csv')):
  if f.stem[5:6].isdigit() and not (dir/('null_'+f.name)).exists():check(f)
