"""Join two half adders with one shared, unmodified pulse path."""
from half import *
def setup(n,flip):
    delay=8*n-1
    def tform(f):
        def fn(t):
            s=f(t-delay)
            if flip:s=frozenset((x,10-y) for x,y in s)
            return move(s,(2*n-12,n-4))
        return fn
    b,d,e,c=[tform(f) for f in (B,D,E,carry)]
    assert all(tform(A)(j)==E(j) for j in range(8))
    def ready(w,t):
        return start(w[:2],t)|d(t)|e(t)|(b(t) if w[2] else frozenset())
    def final(w,t):
        a0,a1,a2=w
        bit=a0^a1
        if a0*a1:
            return carry(t)|(e(t) if a2 else frozenset())
        return e(t) if bit!=a2 else c(t) if bit*a2 else frozenset()
    return delay,(A,B,D,E,b,d,e),(carry,e,c),ready,final
def check_short(n,flip):
    delay,_,_,ready,final=setup(n,flip)
    for w in product((0,1),repeat=3):
        s=ready(w,-29)
        for _ in range(delay+208):s=step(s)
        if s!=final(w,delay+179):return False
    return True

if __name__=='__main__':
    for n in range(23,81):
        for f in (0,1):
            if check_short(n,f):
                delay,inputs,outputs,ready,final=setup(n,f)
                M=((delay+179)//40+1)*40
                ok=clock_proof(inputs,outputs,3,ready,final,delay+179,M)
                print('one-shot',n,f,'spacing',M,ok,flush=True)
                if ok:sys.exit(0)
    print('no match')
