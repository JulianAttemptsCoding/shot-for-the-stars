from hpx import *
from groups import dir
tab='GaiaSource'
def read1(p,n,rgid):
 u=base+tab+'/'+p
 foot=portion(u,n,n-450000,n-1)
 pf=pq.ParquetFile(io.BytesIO(foot))
 rg=pf.metadata.row_group(rgid)
 cols='source_id ra dec parallax parallax_error pmra pmra_error pmdec pmdec_error ruwe phot_g_mean_mag bp_rp radial_velocity radial_velocity_error'.split()
 chunks=[]
 for j in range(rg.num_columns):
  c=rg.column(j)
  if c.path_in_schema not in cols:continue
  lo=c.dictionary_page_offset or c.data_page_offset;hi=lo+c.total_compressed_size
  if chunks and lo-chunks[-1][1]<1600000:chunks[-1][1]=hi
  else:chunks.append([lo,hi])
 print(p,n,rgid,len(chunks))
 class stream(io.RawIOBase):
  def __init__(self): self.loc=0
  def seekable(self):return True
  def readable(self):return True
  def tell(self):return self.loc
  def seek(self,x,whence=0):
   self.loc=[0,self.loc,n][whence]+x
   return self.loc
  def read(self,size=-1):
   off=self.loc;end=min(n,off+size) if size>=0 else n
   self.loc=end
   if off>=n-len(foot):return foot[off-n:][:end-off]
   for lo,hi in chunks:
    if lo<=off and end<=hi:return portion(u,n,lo,hi-1)[off-lo:end-lo]
   raise ValueError((off,end))
 def part(pair):
  lo,hi=pair
  return len(portion(u,n,lo,hi-1))
 with cf.ThreadPoolExecutor(3) as pool:print(sum(pool.map(part,chunks)))
 t=pq.ParquetFile(stream()).read_row_group(rgid,columns=cols,use_threads=False).to_pandas()
 print(len(t),t.ra.mean(),t.dec.mean())
 return t
if __name__=='__main__':
 p,n=lookup(tab,reg(165,10))[0]
 t=read1(p,n,0)
 t=t[(t.parallax.between(.15,1.85))&(t.ruwe<1.45)&(t.phot_g_mean_mag<18.5)&(t.parallax_error<.12)]
 t.to_csv(dir/'p01110_raw.csv',index=False)
 print(len(t))
