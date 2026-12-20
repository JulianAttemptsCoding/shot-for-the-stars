"""Complete separation, not a lower bound for final correctness. See SLOPE.md."""
import independent as a
from stream_bound import interval,spacing

def hit(d):
 for i in range(max(1,3*d//469-1),3*d//469+3):
  for u in 'AEP':
   for w in 'DH':
    q,s,l,h=interval(u,w)
    if not l<=q*d+i*s<=h:continue
    x=[p[0] for p in a.offset[u]];y=[p[0] for p in a.offset[w]]
    for t in range(min(y)-max(x)-16-d-665*i,max(y)-min(x)+17-d-665*i):
     z=t-d+471*i
     if max(t,z)<0 and a.halo(a.lane(u,t))&a.shift(a.lane(w,z),-i):
      return i,u,w,t,z

def verify():
    phases=set()
    margins=[]
    for d in range(469,938):
        i,u,w,t,z=hit(d)
        assert 1<=i<=6 and z==t-d+471*i and max(t,z)<0
        p=a.shift(a.lane(u,t),i)
        r=a.lane(w,z)
        assert a.halo(p)&r
        assert a.shift(a.lane(u,t-2464),i+3)==a.shift(p,1,(-190,-380))
        assert a.lane(w,z-1520)==a.shift(r,1,(-190,-380))
        assert t-2464-(d+469)+471*(i+3)==z-1520
        phases.add((t%8,z%8))
        margins.append(469*i-3*d)
        assert 2*d>97*i and spacing(i+1)>d
    assert max(margins)==199
    print('469 residues, phase pairs',len(phases),'maximum excess',max(margins))

if __name__=='__main__':
    verify()
