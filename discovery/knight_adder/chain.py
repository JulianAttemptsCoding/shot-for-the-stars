"""Test an arbitrary-width adder built from translates of one full adder."""
from full import *
from network import apart
# Third input is inherited from the previous stage. It is NOT preloaded.
channels=(*lines[:4],*lines[5:],F,G)
def geom(m):
    T=8*m-185
    S=(2*m-22,58-m)
    assert all(move(lines[4](t-T),S)==G(t) for t in range(8))
    return T,S
def stream(f,t,q,T,S):
    # Positive q for a site ahead, negative for one behind.
    p=move(f(t-q*T),times(S,q))
    d=tuple(8*a-T*b for a,b in zip(S,delta(f,8)))
    if q<0:d=times(d,-1)
    assert d[0] and move(p,d)==move(f(t-(q+(8 if q>0 else -8))*T),times(S,q+(8 if q>0 else -8)))
    return p,d
def raycheck(rays,base):
    ordered=[]
    for index,(s,d) in enumerate(rays):
        assert abs(d[0])>max(p[0] for p in s)-min(p[0] for p in s)+2
        if base and not apart(s,d,base,(0,0)):return index,'current'
        for k,(z,e) in enumerate(ordered):
            if not apart(s,d,z,e):return index,k
        ordered.append((s,d))
def check(m,fast=False):
    T,S=geom(m)
    words=list(product((0,1),repeat=3))
    states={w:load(w,0) for w in words}
    for t in range(T):
        if t>=468:assert all(s==goal(w,t) for w,s in states.items())
        base=frozenset().union(*states.values())
        if not fast or t%8==0 or t>T-16:
            rays=[stream(f,t,q,T,S) for q in range(1,9) for f in channels]+[stream(SUM,t,-q,T,S) for q in range(1,9)]
            err=raycheck(rays,base)
            if err:
                print('overlap',m,t,err,flush=True)
                return False
        states={w:step(p) for w,p in states.items()}
    assert all(s==goal(w,T) for w,s in states.items())
    # After the last site sum and final carry have the same mean x speed.
    for t in range(468,476):
        prev=[stream(SUM,t,-q,T,S) for q in range(1,9)]
        for c in (G(t),SUM(t)):
            assert not raycheck(prev,c)
        assert max(x for x,y in SUM(t))+2<min(x for x,y in G(t)) or min(x for x,y in SUM(t))>max(x for x,y in G(t))+2
    return True

if __name__=='__main__':
    for m in range(82,110):
        if check(m,True):
            print('coarse',m,flush=True)
            if check(m):
                print('PASS',m,geom(m))
                break
