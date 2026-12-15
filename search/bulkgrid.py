import prepare
from streamg import *
from density import search
for l,j,r in [(165,0,1),(165,0,2),(165,1,0),(172,0,0),(172,0,1),(178,0,0),(178,0,1),(190,0,0),(190,0,1),(143,0,0)]:
 p,n=lookup(tab,reg(l,10))[j]
 f=dir/f'p{l}_grid{j}{r}.csv'
 try:
  if not f.exists():
   t=read1(p,n,r)
   t=t[(t.parallax.between(.15,1.85))&(t.ruwe<1.45)&(t.phot_g_mean_mag<18.5)&(t.parallax_error<.12)]
   t.to_csv(f,index=False)
  if not (dir/('dens'+f.name)).exists():search(f)
 except Exception as ex:print('ERR',str(ex)[:150])
