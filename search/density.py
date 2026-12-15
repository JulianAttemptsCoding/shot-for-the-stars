from scan import *
import sys
hunt=pd.read_csv(dir/'hunt24.csv')
hu=bases(hunt.RAdeg,hunt.DEdeg)[0]
def data(file):
 d=pd.read_csv(file).dropna(subset=['pmra','pmdec','parallax']).reset_index(drop=True)
 sky=bases(d.ra,d.dec)[0]
 return d,sky
def position(d,sky,a=.16,w=.24,j=.085):
 return np.c_[np.degrees(sky)/a,d.pmra/w,d.pmdec/w,d.parallax/j]
def search(file):
 d,sky=data(file);out=[]
 for a,w,j in [(.12,.19,.075),(.24,.32,.115),(.44,.44,.08)]:
  v=position(d,sky,a,w,j)
  tree=cKDTree(v)
  count=tree.query_ball_point(v,1.42,return_length=True)
  used=np.zeros(len(v),bool)
  for k in np.argsort(-count):
   if count[k]<5:break
   if used[k]:continue
   p=v[k]
   for it in range(3):
    ix=tree.query_ball_point(p,1.42);p=np.median(v[ix],axis=0)
   used[tree.query_ball_point(p,2.)]=True
   n=len(ix)
   if n<5:continue
   cen=p[:3]*np.radians(a);cen/=np.linalg.norm(cen)
   pm,pm2,pl=p[3:]*[w,w,j]
   sep=np.degrees(np.linalg.norm(unit-cen,axis=1))
   u=np.argmin(np.hypot(sep/.35,(1000/dist-pl)/.1))
   h=np.argmin(np.linalg.norm(np.c_[np.degrees(hu-cen)/.5,(hunt.pmRA-pm)/.5,(hunt.pmDE-pm2)/.5,(hunt.Plx-pl)/.12],axis=1))
   near=tree.query_ball_point(p,3.3,return_length=True)
   m=d.iloc[ix]
   rv=m.radial_velocity.dropna()
   out.append([file.stem,k,a,n,near,round(np.degrees(np.arctan2(cen[1],cen[0]))%360,5),round(np.degrees(np.arcsin(cen[2])),5),pl,pm,pm2,len(rv),rv.median() if len(rv) else None,rv.std(),cat.Name[u],sep[u],1000/dist[u],hunt.Name[h],np.degrees(np.linalg.norm(hu[h]-cen)),np.hypot(hunt.pmRA[h]-pm,hunt.pmDE[h]-pm2)])
 t=pd.DataFrame(out,columns='patch k scale N outer ra dec pl pm pn rvN rv sd ucc sep px hr sepH dv'.split())
 t.to_csv(dir/('dens'+file.name),index=False)
 print(file,len(d),len(t))
 return t
def show():
 t=pd.concat([pd.read_csv(f) for f in dir.glob('densp*.csv')])
 t['contrast']=t.N/(t.outer-t.N+2)**.35
 q=t[((t.sep>.48)|(abs(t.px-t.pl)>.2))&((t.sepH>.5)|(t.dv>1))].sort_values('contrast',ascending=False)
 q.to_csv(dir/'picks.csv',index=False)
 print(q.head(8).round(2).to_string(index=False))
if __name__=='__main__':
 for f in dir.glob('p*_*.csv'):
  if f.stem[1:].split('_')[0].isdigit() and not (dir/('dens'+f.name)).exists():search(f)
 if list(dir.glob('densp*.csv')):show()
