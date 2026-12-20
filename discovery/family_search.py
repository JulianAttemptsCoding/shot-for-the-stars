"""Branch over free rule outputs only when a seed first encounters them."""
from collections import Counter
from functools import lru_cache
from itertools import product

from rule_family import CLASSES, ROOT, J, RULE, shape, trace
from seeds import anchor, variants
from precedent import evolve


def seed(name):
    return shape((ROOT/(name+'.rle')).read_text().splitlines()[-1])


fixed=trace(J,8)|trace(seed('short'),2)|trace(seed('long'),9)
free=sorted(set(CLASSES.values())-fixed)
assert len(free)==32
bits=[0 if CLASSES[k] in fixed else 1<<free.index(CLASSES[k]) for k in range(512)]


def connected(n):
    seeds={((0,0),)}
    for _ in range(n-1):
        seeds={min(variants(s+(v,))) for s in seeds for x,y in s
               for v in product(range(x-2,x+3),range(y-2,y+3)) if v not in s}
    return seeds


@lru_cache(maxsize=25000)
def neighborhoods(s):
    masks={}
    for x,y in s:
        for i,j in product(range(-1,2),repeat=2):
            p=x+i,y+j
            masks[p]=masks.get(p,0)|(1<<(4+3*j+i))
    required=0
    for k in masks.values():
        required |= bits[k]
    return required,tuple((p,bits[k]) for p,k in masks.items() if RULE[k] or bits[k])


def walk(s,known,on,seen,x=0,y=0,limit=32):
    if not s:
        yield 'empty',known,on,0,0,0
        return
    if s in seen:
        t,i,j=seen[s]
        yield ('move' if (x,y)!=(i,j) else 'fixed'),known,on,len(seen)-t,x-i,y-j
        return
    if len(seen)>=50 or len(s)>80:
        yield 'open',known,on,0,0,0
        return
    need,options=neighborhoods(s)
    undecided=need & ~known
    if undecided:
        bit=undecided & -undecided
        for choice in (0,bit):
            if (on|choice).bit_count()<=limit:
                yield from walk(s,known|bit,on|choice,seen,x,y,limit)
        return
    nxt=[p for p,b in options if not b or on&b]
    state,dx,dy=anchor(nxt) if nxt else ((),0,0)
    seen[s]=len(seen),x,y
    yield from walk(state,known,on,seen,x+dx,y+dy,limit)
    del seen[s]


def scan(n):
    counts=Counter()
    for s in sorted(connected(n)):
        total=0
        for kind,known,on,period,dx,dy in walk(s,0,0,{}):
            copies=1<<(32-known.bit_count())
            total+=copies
            counts[kind]+=1
            if kind=='move':
                print('mover',s,period,dx,dy,known,on,copies,flush=True)
                return
            if counts.total()>250000:
                print('budget stop',s,counts)
                return
        assert total==2**32
    print(n,counts,flush=True)


if __name__=='__main__':
    for n in (2,3,4):
        scan(n)
