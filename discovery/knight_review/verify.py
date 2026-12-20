"""Offline certificate for five RLEs. Standard Python 3.10+. Run without -O."""
from itertools import product
from pathlib import Path
import re

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
ROOT = Path(__file__).resolve().parent
NINE = tuple((x,y) for y in (-1,0,1) for x in (-1,0,1))
D = tuple(product(range(-2,3),repeat=2))
EMPTY = frozenset()


def shift(s, a=0, b=0):
    return frozenset((x+a,y+b) for x,y in s)


def norm(s):
    return shift(s,-min(x for x,y in s),-min(y for x,y in s)) if s else EMPTY


def isometries(s):
    for a,b in product((-1,1),repeat=2):
        yield frozenset((a*x,b*y) for x,y in s)
        yield frozenset((a*y,b*x) for x,y in s)


def orbit(s):
    return {norm(t) for t in isometries(s)}


def mask(s):
    return sum(256 >> j for j,p in enumerate(NINE) if p in s)


def canonical(i):
    pts = {p for j,p in enumerate(NINE) if i & (256 >> j)}
    return min(map(mask,isometries(pts)))


REP = [canonical(i) for i in range(512)]
assert len(set(REP))==102


def read(name):
    header,body = [l for l in (ROOT/(name+".rle")).read_text(encoding="utf-8").splitlines()
                   if l and not l.startswith("#")]
    w,h,code = re.fullmatch(r"x = (\d+), y = (\d+), rule = MAP(\S+)",header).groups()
    alphabet = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/"
    bits = "".join(format(alphabet.index(c),"06b") for c in code)
    assert len(bits)==516 and bits[512:]=="0000" and bits[0]=="0"
    table = tuple(map(int,bits[:512]))
    assert all(table[k]==table[REP[k]] for k in range(512))
    x = y = 0
    pts = set()
    for run,c in re.findall(r"(\d*)([ob$])",body):
        n = int(run or 1)
        if c=="$":
            x,y = 0,y+n
        else:
            if c=="o":
                pts.update((x+j,y) for j in range(n))
            x += n
    assert re.fullmatch(r"(?:\d*[ob$])+!",body)
    assert (max(x for x,y in pts)+1,max(y for x,y in pts)+1)==(int(w),int(h))
    return frozenset(pts),table


def neighborhood(s):
    # Scatter each live input's bit to the nine sites that can see it.
    codes = {}
    for x,y in s:
        for j,(dx,dy) in enumerate(NINE):
            p = x-dx,y-dy
            codes[p] = codes.get(p,0) | (256 >> j)
    return codes


def step(s,table,used=None):
    codes = neighborhood(s)
    if used is not None:
        used.add(0)
        used.update(REP[i] for i in codes.values())
    return frozenset(p for p,i in codes.items() if table[i])


def path(s,table,ticks,used):
    states = [s]
    for _ in range(ticks):
        states.append(step(states[-1],table,used))
    return states


def counts(used,table):
    return {k:table[k] for k in used}


def combine(*rules):
    out = {}
    for rule in rules:
        for k,v in rule.items():
            assert out.setdefault(k,v)==v, k
    return out


def certificate():
    j,base = read("julian")
    short,r1 = read("short")
    long,r2 = read("long")
    p,rp = read("puffer36")
    m,rm = read("mover58")
    assert r1==base==r2 and len(long)==len(short)==5 and len(p)==len(m)==4
    assert p=={(0,0),(0,4),(1,1),(1,3)} and m=={(0,0),(1,1),(1,4),(2,3)}
    u,v,z = set(),set(),set()
    js = path(j,base,8,u)
    assert len({norm(s) for s in js[:8]})==8
    disp = [d for d in D if shift(j,*d)==js[-1]]
    assert len(disp)==1 and sorted(map(abs,disp[0]))==[1,2]
    phases = set().union(*(orbit(s) for s in js[:8]))
    ss,ll = path(short,base,10,v),path(long,base,17,z)
    for states,start in [(ss,2),(ll,9)]:
        assert next(i for i,s in enumerate(states) if norm(s) in phases)==start
        assert next(i for i,s in enumerate(states) if norm(s) in orbit(j))==start+4
        assert norm(states[start])==norm(states[start+8])
    assert norm(ll[7]) in orbit(short)
    fixed = counts(u|v|z,base)
    assert len(fixed)==70 and u<=v and u<=z
    assert v<=z and (len(u),len(v))==(58,60)
    print("Knight displacement",disp[0],"fixed classes",len(u),len(v),len(z),len(fixed))
    used = set()
    s = path(p,rp,60,used)
    h = s[24:]
    tile = frozenset([(0,0),(0,2),(0,4),(2,-2),(2,6),(4,0),(4,2),(4,4)])
    t = path(tile,rp,4,used)
    assert t[4]==tile and len(set(t[:4]))==4
    assert h[36]==tile|shift(h[0],12) and len(h[0])==12 and len(tile)==8
    gaps = []
    for i in range(36):
        tx = [x for x,y in t[i%4]]
        gaps.append((12+min(x for x,y in h[i])-max(tx),12+min(tx)-max(tx)))
    assert min(min(g) for g in gaps)>2
    pfix = counts(used,rp)
    history = s
    used = set()
    s = path(m,rm,59,used)
    assert len({norm(q) for q in s[:59]})==59 and s[59]==shift(s[1],0,-2)
    mfix = counts(used,rm)
    print("tile gaps",tuple(map(min,zip(*gaps))),"population at 24+36n = 12+8n")
    for label,trans,table,expected in [("puffer",pfix,rp,(27,14,13)),
                                      ("mover",mfix,rm,(17,11,8))]:
        assert all(table[i]==v for i,v in fixed.items())
        fam = combine(fixed,trans)
        free = (102-len(trans),102-len(combine(counts(u,base),trans)),102-len(fam))
        assert free==expected
        print(label,"free bits for exact path alone / with J / with both seeds",*free)
        for bit in (0,1):
            test = [fam.get(k,bit) for k in REP]
            assert path(long,test,17,set())==ll and path(short,test,10,set())==ss
            if label=="puffer":
                assert path(p,test,60,set())==history and path(tile,test,4,set())==t
            else:
                assert path(m,test,59,set())==s
    conflicts = sorted(k for k in pfix.keys()&mfix.keys() if pfix[k]!=mfix[k])
    assert conflicts==[94,118,171,383] and all(pfix[k]==1 for k in conflicts)
    print("incompatible representative indices",conflicts)
    return base,fixed,short,long


if __name__=="__main__":
    certificate()
