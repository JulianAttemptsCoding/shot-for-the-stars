"""Seek a clock that annihilates either carrier if present."""
from route import Track,clock,sub,mul,path
from cascade import *
def matches(n=23,flip=0,g=3):
    delay,inputs,outputs,ready,final=setup(n,flip)
    u,z,v=outputs
    carriers=[Track([f(t) for t in range(5)],(2,0)) for f in (u,v)]
    for q in range(8):
        f=clock(g,q)
        d=sub((16,0),mul(f.d,5))
        def offsets(k):
            for t,r,a,b in carriers[k].encounters(f):
                if not path(a|b,98)[-1]:
                    for i in range(9,24):
                        yield sub(r,mul(d,-i)),t+i*40
        later=dict(offsets(1))
        for r,t in offsets(0):
            if r in later and t>=delay+179 and later[r]>=delay+179:
                yield t,later[r],g,q,r
if __name__=='__main__':
    for n in (23,24,25):
        opts=sorted(matches(n))
        print(n,len(opts),opts[:3],flush=True)
