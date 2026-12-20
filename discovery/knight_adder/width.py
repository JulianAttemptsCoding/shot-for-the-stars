"""Alternative certificate. Classify interactions by past, present or future."""
from chain import *
T,S=geom(82)
def sub(a,b):return a[0]-b[0],a[1]-b[1]
def separated(s,q):
    return max(x for x,y in s)+2<min(x for x,y in q)
def halo(s):
    return {(x+i,y+j) for x,y in s for i in (-2,-1,0,1,2) for j in (-2,-1,0,1,2)}
def safe(active,ray):
    s,d=ray
    assert d[0]
    while not (separated(active,s) if d[0]>0 else separated(s,active)):
        if s&halo(active):return False
        s=move(s,d)
    return True

def incoming():
    # From the earlier site's frame use u=r-8N < 0. Later site offset is l+8M.
    for r in range(-8,0):
        for i,f in enumerate(channels):
            v=delta(f,8)
            assert step(f(r))==f(r+1)
            for j,g in enumerate(channels):
                w=delta(g,8)
                # At the same site, move f by w-v for each extra block into the past.
                if i<j:
                    u=sub(w,v)
                    if u==(0,0):
                        assert not halo(f(r))&g(r)
                    elif u[0]:
                        assert safe(g(r),(f(r),u))
                    else:
                        assert safe({(y,x) for x,y in g(r)},({(y,x) for x,y in f(r)},u[::-1]))
                for l in range(1,9):
                    z,d=stream(g,r,l,T,S)
                    # Hold g in its translated frame. Extra time into the past
                    # moves f by w-v. Eight extra stages move g by 8S-Tw.
                    assert apart(z,d,f(r),sub(w,v)),(r,i,j,l)
    print('PASS infinite approaches and all pairwise incoming lanes',flush=True)

def validate():
    incoming()
    states={w:load(w,0) for w in product((0,1),repeat=3)}
    for t in range(T):
        if t>=468:assert all(s==goal(k,t) for k,s in states.items())
        live=frozenset().union(*states.values())
        future=[stream(f,t,r,T,S) for r in range(1,9) for f in channels]
        past=[stream(SUM,t,-r,T,S) for r in range(1,9)]
        assert all(safe(live,ray) for ray in past+future)
        # Past sums move further left with increasing distance in stages.
        assert all(d[0]<0 for s,d in past) and all(d[0]>0 for s,d in future)
        assert all(separated(past[j+1][0],past[j][0]) for j in range(7))
        assert separated(move(*past[0]),past[7][0])
        assert separated(past[0][0],frozenset().union(*(s for s,d in future)))
        states={word:step(s) for word,s in states.items()}
    assert all(s==goal(k,T) for k,s in states.items())
    for t in range(468,476):
        assert step(G(t))==G(t+1) and step(SUM(t))==SUM(t+1)
        assert separated(SUM(t),G(t)) and separated(stream(SUM,t,-1,T,S)[0],SUM(t))
    print('PASS width induction, stage delay',T,'shift',S,'including all output tails')
if __name__=='__main__':validate()
