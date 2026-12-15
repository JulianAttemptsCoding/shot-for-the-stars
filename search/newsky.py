from streamg import *
def load_region(l,b,j=0,rg=0):
 p,n=lookup(tab,reg(l,b))[j]
 f=dir/f'outer{l}_{b}_{j}_{rg}.csv'
 if not f.exists():
  t=read1(p,n,rg)
  t=t[(t.parallax.between(.18,1.85))&(t.ruwe<1.45)&(t.phot_g_mean_mag<18.5)&(t.parallax_error<.12)]
  print(f,len(t));t.to_csv(f,index=False)
 return f
if __name__=='__main__':
 for l in [105,85,94,120,130,255,270,288]:
  try:load_region(l,12)
  except Exception as ex: print(l,str(ex)[:72])
