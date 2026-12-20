"""A finite certificate of unbounded fan-out in Julian's original MAP rule."""
import base64, itertools, math, sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
KEY=(HERE.parent/'knight_collisions/julian.rle').read_text(encoding='utf8').split('MAP')[1].split()[0]
R=tuple(int(b) for n in base64.b64decode(KEY+'==') for b in format(n,'08b'))
assert len(R)==512 and not R[0]
if not __debug__:raise RuntimeError('Enable assertions')
O=(0,0)
U=(2,1)
V=(-1,2)
W=(2,-1)
def update(s):
    cells={}
    for x,y in s:
        for i,j in itertools.product((-1,0,1),repeat=2):
            p=x+i,y+j
            cells[p]=cells.get(p,0)|(1<<(4+i+3*j))
    return frozenset(k for k,v in cells.items() if R[v])

def move(s,d):
    return frozenset((x+d[0],y+d[1]) for x,y in s)
def mul(n,d):return (n*d[0],n*d[1])
def sub(a,b):return (a[0]-b[0],a[1]-b[1])
def dot(a,b):return a[0]*b[0]+a[1]*b[1]
def trace(s,n):
    seq=[frozenset(s)]
    for _ in range(n):seq.append(update(seq[-1]))
    return seq

J=trace({(0,0),(1,0),(2,0),(3,0),(2,1),(2,2),(0,3),(2,3),(1,4)},8)
assert J[8]==move(J[0],U)
def knight(t):
    return move(J[t%8],mul(t//8,U))
def A(t):return knight(t+5)
def B(t):return frozenset((1-y,x-5) for x,y in knight(t))
def C(t):return frozenset((x-9,1-y) for x,y in knight(t))
def clear(s,d,z,e):
    """A separating linear form for s+i*d versus z+j*e for every i,j >= 0."""
    for h in ((1,0),(-1,0),(0,1),(0,-1),(1,1),(-1,1),(1,-1),(-1,-1),(1,2),(-1,-2),(2,-1),(-2,1)):
        if dot(h,d)>0 or dot(h,e)<0:continue
        if min(dot(h,p) for p in z)-max(dot(h,p) for p in s)>2*(abs(h[0])+abs(h[1])):
            return True
    assert d!=O or e!=O
    if d==O:
        return clear(z,e,s,d)
    if e==O:
        # Check exact distances for the finite prefix before the ray
        # leaves the active box in a monotone coordinate forever.
        j=max(range(2),key=lambda k:abs(d[k]))
        sign=1 if d[j]>0 else -1
        border=max(sign*p[j] for p in z)+2
        halo={(x+i,y+k) for x,y in z for i in range(-2,3) for k in range(-2,3)}
        while min(sign*p[j] for p in s)<=border:
            if s&halo:return False
            s=move(s,d)
        return True
    return False

def array_proof(L,debug=False):
    """At any time choose the current copy site, even if it is empty."""
    assert L>=13 and not L%8
    just=trace(B(0)|C(0),L)
    one=trace(A(0)|B(0)|C(0),L)
    assert not just[13] and all(just[t] for t in range(13))
    assert all(one[t]==A(t)|C(t) for t in range(4,L+1))
    assert all(update(f(t))==f(t+1) and f(t+8)==move(f(t),d)
               for f,d in ((A,U),(B,V),(C,W)) for t in range(8))
    for t in range(L):
        active=just[t]|one[t]|A(t)
        rays=[]
        # Clock B and C from future sites and any surviving C from past sites.
        for f,v,j in ((B,V,1),(C,W,1),(C,W,-1)):
            d=mul(j*L//8,sub(U,v))
            s=move(f(t),d)
            assert s==move(f(t-j*L),mul(j*L//8,U))
            if not clear(s,O,move(s,d),d):
                if debug:print('same lane overlap',L,t,f.__name__)
                return False
            for q,e in [(active,O),*rays]:
                if not clear(s,d,q,e):
                    if debug:print('overlap or inconclusive',L,t,f.__name__,j,e)
                    return False
            rays.append((s,d))
    return True

def train_bound(k,L):
    """Derive a sufficient period M for any finite word stream.
    Assign each cell to a tube v*t/8 + offset. Use scaled integer coordinates.
    """
    assert k>=1 and L%8==0
    states=[trace(B(0)|C(0),13),trace(A(0)|B(0)|C(0),13)]
    # Enclose every transient in the tube for A, including zero-bit collisions.
    # For a free lane every offset is periodic modulo eight.
    offsets={v:{sub(mul(8,p),mul(t,v)) for t in range(8) for p in f(t)}
             for f,v in ((A,U),(B,V),(C,W))}
    offsets[U].update(sub(mul(8,p),mul(t,U)) for h in states for t,s in enumerate(h) for p in s)
    if L==32:
        # Prove M=64*(k+1) for all integers k>=1, not just test cases.
        # At k=1 the linear bound must fit by tick 128. Its slope
        # as another site is added must be at most 64 ticks per site.
        for v,w in itertools.product(offsets,repeat=2):
            h=tuple(i+j for i,j in zip(v,w))
            diff=max(dot(h,p) for p in offsets[w])-min(dot(h,p) for p in offsets[v])
            slope=L*(max(0,dot(h,sub(U,w)))-min(0,dot(h,sub(U,v))))
            assert dot(h,v)==dot(h,w)>0
            assert diff+16*sum(map(abs,h)) < 128*dot(h,v)
            assert slope <= 64*dot(h,v)
    # A copy at site i shifts each tube's offset by i*L*(U-v).
    # The extrema of every linear form on these shifts are at the ends.
    for v in offsets:
        offsets[v] |= set(move(offsets[v],mul((k-1)*L,sub(U,v))))
    lower=[]
    for v,w in itertools.product(offsets,repeat=2):
        h=(v[0]+w[0],v[1]+w[1])
        assert dot(h,v)==dot(h,w)>0
        # At one global time the older cell is v*t+s and the younger
        # one w*(t-m*M)+z. Exclude distance <=16 in scaled coordinates.
        separation=max(dot(h,p) for p in offsets[w])-min(dot(h,p) for p in offsets[v])
        lower.append((separation+16*(abs(h[0])+abs(h[1])))//dot(h,v))
    return (max(lower)//8+1)*8

def start(x,k,L,t):
    assert t<=0
    s=set(A(t)) if x else set()
    for i in range(k):
        for f in (B,C):
            s.update(move(f(t-i*L),mul(i*L//8,U)))
    return frozenset(s)
def end(x,k,L,t):
    assert t>=(k-1)*L+13
    if not x:return frozenset()
    return A(t).union(*(move(C(t-i*L),mul(i*L//8,U)) for i in range(k)))
if __name__=='__main__':
    assert array_proof(32)
    assert train_bound(1000000,32)==64000064
    for L in range(16,41,8):
        ok=array_proof(L,True)
        if ok:
            print('PASS pitch',L,'input periods for 1,2,3,7 copies plus original',
                  *[train_bound(k,L) for k in [1,2,3,7]])
