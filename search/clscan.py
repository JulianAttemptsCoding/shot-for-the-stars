from density import *
from scipy.stats import spearmanr
def find(file):
 d,sky=data(file)
 uct=cKDTree(unit)
 hrt=cKDTree(hu)
 hits=[]
 for a,w,j in [(.12,.19,.075),(.22,.27,.095),(.065,.15,.06)]:
  v=position(d,sky,a,w,j);tree=cKDTree(v)
  count=tree.query_ball_point(v,1.42,return_length=True)
  loc=np.where(count>=7)[0]
  b=tree.query_ball_point(v[loc],3.3,return_length=True)
  score=(count[loc]-.04*b)/np.sqrt(.04*b+1)
  taken=np.zeros(len(v),bool)
  for index in np.argsort(-score):
   k=loc[index]
   if score[index]<3.4:break
   if taken[k]: continue
   p=v[k]
   for _ in range(3):p=np.median(v[tree.query_ball_point(p,1.42)],axis=0)
   ix=tree.query_ball_point(p,1.43);taken[tree.query_ball_point(p,2.1)]=True
   if len(ix)<7:continue
   c=p[:3];c=c/np.linalg.norm(c)
   u,ui=uct.query(c);h,hi=hrt.query(c)
   u,h=np.degrees([u,h])
   t=d.iloc[ix]
   pm,pn,pl=p[3:]*[w,w,j]
   rho=spearmanr(t.phot_g_mean_mag,t.bp_rp,nan_policy='omit').statistic
   m=np.hypot(t.pmra-pm,t.pmdec-pn).median()
   rv=t.radial_velocity.dropna()
   hits.append([file.stem,k,a,len(ix),tree.query_ball_point(p,3.3,return_length=True),t.ra.median(),t.dec.median(),pm,pn,pl,rho,m,len(rv),rv.std(),cat.Name[ui],u,hunt.Name[hi],h,score[index]])
 x=pd.DataFrame(hits,columns='patch k scale n outer ra dec pm pn pl rho width nv rvstd ucc sep hunt sepH score'.split())
 x.to_csv(dir/('test_'+file.name),index=False)
 print(file.stem,len(d),len(x),flush=True)
def report():
 hits=pd.concat([pd.read_csv(f) for f in dir.glob('test_outer*.csv')],ignore_index=True)
 q=hits[(hits.sep>.18)&(hits.sepH>.2)&(hits.rho>.63)].copy()
 q['rank']=q.rho**3*q.n/np.sqrt(1+q.outer*.04)/(q.width+.05)
 q=q.sort_values('rank',ascending=False)
 q.to_csv(dir/'pending.csv',index=False)
 print(len(q));print(q.head(8)[['patch','k','n','outer','ra','dec','pl','rho','width','ucc','sep']].round(3).to_string(index=False))
if __name__=='__main__':
 for f in sorted(dir.glob('outer*_*.csv')):
  if f.stem[5:6].isdigit() and not (dir/('test_'+f.name)).exists():find(f)
 if list(dir.glob('test_outer*.csv')):report()
