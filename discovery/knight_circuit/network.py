"""A four-input circuit built from three Julian's Knight NAND gates.
All offsets and times are integer. No boundary conditions or outside events.
"""
from base64 import b64decode
from pathlib import Path
from itertools import product
from functools import lru_cache
import sys

if not __debug__:
    raise RuntimeError("Checks require Python without -O")
ROOT=Path(__file__).resolve().parent
KEY=(ROOT.parent/'knight_collisions'/'julian.rle').read_text(encoding='utf8').split("MAP")[1].split()[0]
RULE=[int(bit) for byte in b64decode(KEY+'==',validate=True) for bit in format(byte,'08b')]
assert len(RULE)==512 and RULE[0]==0
DELTA=[(i,j,1<<(4+i+3*j)) for i in range(-1,2) for j in range(-1,2)]
def step(s):
    bits={}
    for x,y in s:
        for i,j,bit in DELTA:
            pos=x+i,y+j
            bits[pos]=bits.get(pos,0)|bit
    return frozenset(p for p,k in bits.items() if RULE[k])

def move(s,d):
    return frozenset((x+d[0],y+d[1]) for x,y in s)

def mirror(s):
    return frozenset((x,10-y) for x,y in s)

Q=frozenset((x,y) for x in [15,16] for y in [-2,-1,11,12])
J=[frozenset(((0,0),(1,0),(2,0),(3,0),(2,1),(2,2),(0,3),(2,3),(1,4)))]
for _ in range(7):
    J.append(step(J[-1]))
assert step(Q)==Q and step(J[7])==move(J[0],(2,1))

def A(t):
    n,r=divmod(t,8)
    return move(J[r],(2*n,n))

def R(t):
    return frozenset((y+17,x-10) for x,y in A(t+3))

def truth(word):
    a,b,c,d=word
    return a*b or c*d

def label(word):
    return ''.join(map(str,word))

WORDS=list(product((0,1),repeat=4))

def geometry(k):
    delay=8*k-3
    def trans(s):
        return frozenset((y+10-2*k,x-17-k) for x,y in s)
    base=Q|trans(Q)|mirror(trans(Q))
    assert len(base)==24 and step(base)==base
    def lanes(t):
        a=trans(A(t))
        b=trans(mirror(A(t)))
        r=trans(R(t))
        assert r==A(t-delay)
        return (a,b,mirror(a),mirror(b),r,mirror(r),R(t-delay))
    def ready(word,t):
        return base.union(*(lane for lane,present in zip(lanes(t),(*word,1,1,1)) if present))
    def out(t):
        return R(t-delay)
    return delay,base,lanes,ready,out

def apart(s,ds,v,dv):
    # All pairs s+i*ds and v+j*dv, i,j independently >=0.
    for x,y in ((1,0),(-1,0),(0,1),(0,-1),(1,1),(1,-1),(-1,1),(-1,-1)):
        if x*ds[0]+y*ds[1]>0 or x*dv[0]+y*dv[1]<0:
            continue
        if min(x*a+y*b for a,b in v)-max(x*a+y*b for a,b in s)>2*(abs(x)+abs(y)):
            return True
    # Solve ds*i - dv*j = offset exactly, for nonnegative integers i and j.
    a,b=ds
    c,d=dv
    det=b*c-a*d
    assert a and (det or dv in (ds,(-a,-b),(0,0)))
    for x,y in s:
        for u,w in v:
            for p in range(u-x-2,u-x+3):
                if not det and (p%a or (p//a<0 and ds!=dv)):
                    continue
                for q in range(w-y-2,w-y+3):
                    if not det:
                        if b*(p//a)==q:
                            return False
                    else:
                        im=c*q-d*p
                        jm=a*q-b*p
                        if im%det==jm%det==0 and im//det>=0 and jm//det>=0:
                            return False
    return True

def proof(k,spacing,verbose=False):
    delay,base,lanes,ready,out=geometry(k)
    assert spacing%8==0 and spacing>=delay+62
    cases={w:ready(w,0) for w in WORDS}
    incoming=[tuple(a-b for a,b in zip(min(s),min(v))) for s,v in zip(lanes(-spacing),lanes(0))]
    outgoing=spacing//8,spacing//4
    for t in range(spacing):
        rays=list(zip(lanes(t-spacing),incoming))+[(out(t+spacing),outgoing)]
        assert all(move(s,d)==v for (s,d),v in zip(rays,(*lanes(t-2*spacing),out(t+2*spacing))))
        assert [step(s) for s,d in rays]==[*lanes(t-spacing+1),out(t+spacing+1)]
        active=base.union(*cases.values())
        for i,(s,d) in enumerate(rays):
            # For two copies of the same signal subtract the common index.
            assert max(abs(a) for a in d)>max(max(p[j] for p in s)-min(p[j] for p in s) for j in (0,1))+2
            for j,(v,e) in enumerate(rays[:i]+[(active,(0,0))]):
                if not apart(s,d,v,e):
                    if verbose: print('separation unproved',k,spacing,t,i,j)
                    return False
        cases={w:step(s) for w,s in cases.items()}
        if t+1>=delay+62:
            for w,s in cases.items():
                if s!=base.union(out(t+1) if truth(w) else ()):
                    if verbose: print("slot failure",k,t+1,w)
                    return False
    return True

def run(k,spacing,words):
    delay,base,lanes,ready,out=geometry(k)
    s=base.union(*(ready(w,-16-i*spacing) for i,w in enumerate(words)))
    start=s
    # Direct simulation of the complete lattice, including every incoming
    # and outgoing pulse as well as all six absorbers.
    stop=(len(words)-1)*spacing+delay+62
    for t in range(-16,stop):
        s=step(s)
    expected=base.union(*(out(stop-i*spacing) for i,w in enumerate(words) if truth(w)))
    assert s==expected
    return start,s

def rle(s,name,comment):
    xl,xh=min(x for x,y in s),max(x for x,y in s)
    yl,yh=min(y for x,y in s),max(y for x,y in s)
    rows=[''.join('o' if (x,y) in s else 'b' for x in range(xl,xh+1)).rstrip('b') for y in range(yl,yh+1)]
    data='$'.join(rows)+'!'
    return ('#N '+name+'\n#C '+comment+f'\nx = {xh-xl+1}, y = {yh-yl+1}, rule = MAP{KEY}\n'
            +''.join(data[i:i+70]+'\n' for i in range(0,len(data),70)))

if __name__=='__main__':
    assert proof(15,192,True)
    print("PASS k=15, spacing=192")
