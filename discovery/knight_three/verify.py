"""Independent review of three-cell J precursors, using only Python 3.10+.
Default: replay three examples. --full: prove lower bounds by enumeration.
"""
from base64 import b64decode
from functools import lru_cache
from itertools import combinations, product
from math import comb
from pathlib import Path
import re
import sys

if not __debug__:
    raise RuntimeError("Enable Python assertions")
ROOT = Path(__file__).resolve().parent


def read(name):
    header,body = [l for l in (ROOT/(name+'.rle')).read_text(encoding='utf8').splitlines()
                   if l.strip() and not l.startswith('#')]
    encoded = header.split('MAP')[1]
    data = b64decode(encoded+'==',validate=True)
    assert len(data)==64 and re.fullmatch(r'(?:[0-9]*[ob$])+!',body)
    values = [(v>>i)&1 for v in data for i in range(7,-1,-1)]
    x=y=0
    points = set()
    for n,s in re.findall(r'(\d*)([ob$])',body):
        for _ in range(int(n or 1)):
            if s=='$':
                x=0
                y+=1
            else:
                if s=='o':
                    points.add((x,y))
                x+=1
    assert not values[0] and all(values[i]==values[CLASS[i]] for i in range(512))
    return frozenset(points),values


def images(s):
    for _ in range(4):
        yield s
        yield frozenset((-x,y) for x,y in s)
        s=frozenset((-y,x) for x,y in s)


def translate(s,u,v):
    return frozenset((x+u,y+v) for x,y in s)


def norm(s):
    if not s:
        return s
    x,y=zip(*s)
    return translate(s,-min(x),-min(y))


def shape(s):
    return min(tuple(sorted(norm(q))) for q in images(s))


def representative(k):
    cells=frozenset((i%3-1,i//3-1) for i in range(9) if k&(1<<i))
    return min(sum(1<<(x+1+3*(y+1)) for x,y in t) for t in images(cells))


CLASS=[representative(i) for i in range(512)]
assert len(set(CLASS))==102


@lru_cache(2500)
def blocks(s):
    # Gather 3x3 bits in row order over the full bounding box and margin.
    out={0:[]}
    if s:
        xs,ys=zip(*s)
        for y in range(min(ys)-1,max(ys)+2):
            for x in range(min(xs)-1,max(xs)+2):
                index=0
                for j in (y-1,y,y+1):
                    for i in (x-1,x,x+1):
                        index=2*index+((i,j) in s)
                out.setdefault(CLASS[index],[]).append((x,y))
    return out


def trajectory(s,rule,ticks):
    seen=set()
    states=[s]
    for _ in range(ticks):
        q=blocks(s)
        seen.update(q)
        s=frozenset(p for k,v in q.items() if rule[k] for p in v)
        states.append(s)
    return states,seen


J,BASE=read('julian')
ORBIT,FIXED=trajectory(J,BASE,8)
PHASES={norm(t) for s in ORBIT[:8] for t in images(s)}
FREE=set(CLASS)-FIXED
assert len(PHASES)==64 and ORBIT[8]==translate(J,2,1)
assert all(any((x,y)!=(u,v) and max(abs(x-u),abs(y-v))<=2 for u,v in s)
           for s in PHASES for x,y in s)
assert len(FREE)==44 and not any(BASE[i] for i in FREE)
assert {0,1,2}<=FIXED and all(BASE[i]==0 for i in (0,1,2)) and 16 in FREE
SOLUTIONS={6:{16,40,61,68,118,123,186},7:{16,61,70,119,187,367},11:{16,68,87,113,123}}


def examples():
    for tick,en in SOLUTIONS.items():
        start,rule=read('tick'+str(tick))
        assert shape(start)==((0,0),(0,2),(2,4))
        assert {k for k in set(CLASS) if BASE[k]!=rule[k]}==en<=FREE
        assert trajectory(J,rule,8)[0]==ORBIT
        states,used=trajectory(start,rule,tick+12)
        assert next(i for i,s in enumerate(states) if norm(s) in PHASES)==tick
        assert norm(states[tick+4])==J
        assert states[tick+12]==translate(states[tick+4],2,1)
        assert en<=used
        for bit in (0,1):
            extreme=[rule[i] if CLASS[i] in used|FIXED else bit for i in range(512)]
            assert trajectory(start,extreme,tick+12)[0]==states
        print("entry",tick,"upright J",tick+4,"changes",len(en),"free bits",len(FREE-used))
        if tick==6:
            assert used&FREE==en|{41,69,87}
            assert start=={(0,0),(2,0),(4,2)}
            assert states[10]==translate(J,2,0)


@lru_cache(None)
def weight(unknown,available):
    return sum(comb(unknown,i) for i in range(min(unknown,available)+1))


def explore(start,cap,deadline=None,pair=False):
    # Count underlying rules, not individual branches. Fix one free class
    # at a time. Each leaf covers every still-unread assignment under cap.
    reach=0
    hits=[]
    def visit(s,elapsed,seen,on,off):
        nonlocal reach
        key=s if pair else norm(s)
        left=cap-len(on)
        if not pair and key in PHASES:
            hits.append((elapsed,on,off))
        elif s and key not in seen and (pair or len(s)>=3) and elapsed!=deadline:
            if pair:
                reach=max(reach,max(abs(p[i]-a[i]) for p in s for a in start for i in (0,1)))
            # A square symmetry up to translation persists at every later
            # tick. None of the eight J phases has such a symmetry. This
            # excludes even symmetric patterns that grow without limit.
            if not pair and len({norm(t) for t in images(s)})<8:
                return weight(44-len(on)-len(off),left)
            assert elapsed<300 and len(s)<512, (start,elapsed,on,"unresolved branch")
            parts=blocks(s)
            unassigned=(parts.keys()&FREE)-on-off
            if unassigned and left:
                k=max(unassigned)
                return (visit(s,elapsed,seen,on|{k},off)
                        +visit(s,elapsed,seen,on,off|{k}))
            nxt=frozenset(p for k,pts in parts.items() if BASE[k] or k in on for p in pts)
            return visit(nxt,elapsed+1,seen|{key},on,off|unassigned)
        return weight(44-len(on)-len(off),left)
    total=visit(start,0,set(),set(),set())
    assert total==weight(44,cap)
    return reach,hits


def box(n,span):
    points=product(range(span+1),repeat=2)
    return {shape(frozenset(s)) for s in combinations(points,n)
            if min(x for x,y in s)==min(y for x,y in s)==0}


def full():
    pairs=box(2,2)
    assert len(pairs)==5
    reach=max(explore(frozenset(p),44,pair=True)[0] for p in pairs)
    seeds=box(3,max(4,reach+2))
    print("pair reach",reach,"box symmetry classes",len(seeds),flush=True)
    for cap,deadline,want in [(4,None,None),(5,11,11),(6,7,7),(44,6,6)]:
        allhits=[]
        for start in sorted(seeds):
            _,hits=explore(frozenset(start),cap,deadline)
            allhits.extend((t,start,on,off) for t,on,off in hits)
        print("changes <=",cap,"through",deadline or "resolution","rules per start",
              weight(44,cap),"success leaves",len(allhits),flush=True)
        if want is None:
            assert not allhits
            continue
        assert min(t for t,_,_,_ in allhits)==want
        assert any(on==SOLUTIONS[want] for t,s,on,off in allhits if t==want)
        if want==6:
            assert len(allhits)==1
            t,start,on,off=allhits[0]
            assert start==((0,0),(0,2),(2,4)) and off=={41,69,87} and on==SOLUTIONS[6]
            print("exact six-tick rules",2**(44-len(on|off)))


if __name__=="__main__":
    examples()
    if "--full" in sys.argv:
        full()
    print("PASS")
