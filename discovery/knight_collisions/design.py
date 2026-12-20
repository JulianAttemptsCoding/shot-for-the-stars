"""Offline construction of the clean single-lane gates."""
from itertools import product
from scatter import *
from witness import PAIR

BLOCK = frozenset(product(range(2),repeat=2))

def mirror(p):
    return frozenset((x,10-y) for x,y in p)

def blockers(r):
    p = shift(BLOCK,r)
    return p | mirror(p)

def builds():
    for t,r,u,v in A.encounters(Track([BLOCK])):
        for i,s in enumerate(path(u|v,24)):
            if s!=v: continue
            for k in range(0,8):
                a,b = r[0]+2*k,r[1]+k
                p=blockers((a,b))
                if b<7 or step(p)!=p or touching(PAIR,p):continue
                solo = path(p|A(0),t+8*k+i)
                both = path(p|PAIR,13)
                if solo[-1]!=p or both[-1] != p|shift(C(0),(3,2)): continue
                if not split_forever(Track([p]),Track(tuple(shift(z,(3,2)) for z in C.states),C.d)): continue
                yield (a,b),t+8*k,i,p
            break

def reftarget(q):
    return Track(tuple(transform(A(i+q),1) for i in range(8)),(1,2))

def annihilations():
    # Relative time 13 = first C phase at (3,2). Pick one simultaneous clock.
    for q in range(1):
        ref = reftarget(q)
        # Reference q=0 at C phase zero. Coprime periods ensure no phase is missed.
        for t,r,u,v in C.encounters(ref):
            for i,s in enumerate(path(u|v,45)):
                if not s:
                    for k in range(-1,3):
                        x,y = r[0]+3+16*k,r[1]+2
                        h = 13+40*k
                        if h+t < 14 or h+t+i>132: continue
                        base = shift(ref(-h),(x,y))
                        yield h+t,i,Track(path(base,7),ref.d)
                    break

def valid(p,ref,stop):
    # At contact the two data signals may be 0/1. Only the all-on case must kill the reference.
    if touching(ref(0),p|PAIR): return False
    if path(p|PAIR|ref(0),stop)[-1] != p: return False
    for s in (frozenset(),A(0),mirror(A(0))):
        if path(p|s|ref(0),stop)[-1] != p|ref(stop): return False
    return True

if __name__=='__main__':
    variants = list(builds())
    print('blockers',[(r,t,i) for r,t,i,p in variants])
    tests = sorted(annihilations(),key=lambda v:v[0]+v[1])
    for r,t,i,p in variants:
        for h,j,ref in tests:
            stop = max(t+i,h+j)
            if valid(p,ref,stop):
                print('blocker',r,'absorption',t+i,'reference hit',h,'extinct',h+j,'reference at zero',sorted(ref(0)))
                break
