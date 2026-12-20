from blind import *
from challenge import groups
# Preserve the actual number of draws per source from the timed run.
DRAWS = [9652, 7638, 10638, 9533, 7698, 11937]
s=pd.read_csv(ROOT/'prior_screen.csv',dtype={'source1':str,'source2':str})
todo=[(i,s.loc[i,k]) for i in (15,12,28) for k in ('source1','source2')]
rows=[]
for j,(i,sid) in enumerate(todo):
 d=pd.read_csv(ROOT/f'epochs/p{i}.csv',dtype={'source_id':str})
 x=d[d.source_id==sid].sort_values('obs_time_rv')
 t=x.obs_time_rv.to_numpy()
 y=x.radial_velocity.to_numpy()
 e=x.radial_velocity_error.to_numpy()
 g=groups(t)-1
 f=np.arange(1/1200,4,1/(6*np.ptp(t)))
 def score(v):return np.nanmax(LombScargle(t,v,e).power(f,method='fast',method_kwds={'trig_sum_kwds':{'oversampling':8}}))
 base=score(y)
 rng=np.random.default_rng(int(sid))
 y=y-np.average(y,weights=1/e**2)
 limit=DRAWS[j]
 n=k=0
 while n<limit:
  v=y*rng.choice([-1.,1.],g.max()+1)[g]
  k+=int(score(v)>=base-1e-7)
  n+=1
 rows.append(dict(row=i,source=sid,groups=g.max()+1,draws=n,exceed=k,fraction=(k+1)/(n+1)))
 pd.DataFrame(rows).to_csv(ROOT/'visit_controls.csv',index=False)
print([(a['draws'],round(a['fraction'],4)) for a in rows])
