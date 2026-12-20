"""Unbounded-grid updates, D4 transforms and exact encounter geometry."""
from pathlib import Path
import base64, itertools, math, re

ROOT = Path(__file__).resolve().parent
SOURCE = (ROOT / 'julian.rle').read_text()
MAP = re.search(r'rule = MAP(\S+)', SOURCE)[1]
RULE = tuple(int(s) for b in base64.b64decode(MAP + '==') for s in f'{b:08b}')
assert len(RULE) == 512 and not RULE[0]
J = frozenset([(0,0),(1,0),(2,0),(3,0),(2,1),(2,2),(2,3),(0,3),(1,4)])
D = tuple(itertools.product(range(-2,3), repeat=2))
D1 = tuple((a,b,1<<(4+3*b+a)) for a,b in itertools.product(range(-1,2),repeat=2))

def step(s):
    masks = {}
    for x,y in s:
        for dx,dy,bit in D1:
            p = x+dx,y+dy
            masks[p] = masks.get(p,0)|bit
    return frozenset(p for p,m in masks.items() if RULE[m])

def path(s,n):
    states = [s]
    for _ in range(n):
        states.append(step(states[-1]))
    return tuple(states)

def shift(s,d):
    return frozenset((x+d[0],y+d[1]) for x,y in s)

def sub(a,b):
    return a[0]-b[0],a[1]-b[1]

def mul(a,k):
    return a[0]*k,a[1]*k

def trans(p,g):
    x,y = p
    if g & 1: x,y = y,x
    return (-x if g&2 else x,-y if g&4 else y)

def transform(s,g):
    return frozenset(trans(p,g) for p in s)

def norm(s):
    if not s: return s
    x,y = zip(*s)
    return shift(s,(-min(x),-min(y)))

def canonical(s):
    return min(tuple(sorted(norm(transform(s,g)))) for g in range(8))

def touching(a,b):
    if len(a)>len(b): a,b=b,a
    return any((x+i,y+j) in b for x,y in a for i,j in D)

def offsets(a,b):
    diff = {(x-u,y-v) for x,y in a for u,v in b}
    return {(x+i,y+j) for x,y in diff for i,j in D}

class Track:
    """States indexed from any integral time, including before the given phase."""
    def __init__(self,s,d=(0,0)):
        self.states = s
        self.p = len(s)
        self.d = d
        assert step(s[-1]) == shift(s[0],d)

    def __call__(self,t):
        q,r = divmod(t,self.p)
        return shift(self.states[r],mul(self.d,q))

    def encounters(self,b):
        """Enumerate all first 3x3 contacts with this pair of phase origins."""
        l = math.lcm(self.p,b.p)
        d = sub(mul(b.d,l//b.p),mul(self.d,l//self.p))
        n = d[0]**2+d[1]**2
        assert n
        earliest = {}
        for t in range(l):
            for x,y in offsets(self(t),b(t)):
                cross = d[0]*y-d[1]*x
                dot = d[0]*x+d[1]*y
                key = cross,dot%n
                v = dot,t,(x,y)
                if key not in earliest or v < earliest[key]: earliest[key]=v
        for _,t,r in sorted(earliest.values()):
            u,v = self(t), shift(b(t),r)
            assert not (u&v) and touching(u,v)
            assert not touching(self(t-1),shift(b(t-1),r))
            yield t,r,u,v

JS = path(J,8)
assert JS[-1] == shift(J,(2,1))
A = Track(JS[:8],(2,1))
FAMILY = {}
for g in range(8):
    for q in range(8):
        seq = tuple(transform(A(t+q),g) for t in range(8))
        track = Track(seq,trans((2,1),g))
        FAMILY[norm(seq[0])] = g,q,track
assert len(FAMILY)==64

def encounters():
    """All ordered encounters (a global symmetry fixes the first velocity)."""
    for g,q,b in FAMILY.values():
        if g:
            for t,r,u,v in A.encounters(b):
                yield g,q,t,r,u,v

def components(s):
    unseen = set(s)
    while unseen:
        stack = [unseen.pop()]
        part = set(stack)
        while stack:
            x,y=stack.pop()
            for i,j in D:
                p=x+i,y+j
                if p in unseen:
                    unseen.remove(p)
                    part.add(p)
                    stack.append(p)
        yield frozenset(part)

