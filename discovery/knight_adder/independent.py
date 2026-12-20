"""Self-contained check of a binary ripple adder. Python 3.10+, no dependencies.

Run this file on its own. The only pattern inputs are the following MAP and J.
No import of the discovery engine, its ray routines or its build files is made.
"""
import base64
from functools import lru_cache
from itertools import product
from collections import Counter

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
MAP = 'BCleWGEkSjNgEeiBhDCAJEijSDKxzDLJFECBsDBAJJAohOiAAyKBJJIIgAJAoBBIBiKBJAgIooIA4BJAqAAIoA'
TABLE = tuple(int(x) for b in base64.b64decode(MAP + '==',validate=True) for x in f'{b:08b}')
assert len(TABLE)==512 and TABLE[0]==0
J0 = frozenset((x,y) for y,row in enumerate(['####','..#.','..#.','#.#.','.#..'])
               for x,p in enumerate(row) if p=='#')
T = 471
S = (142,-24)
LANES = 'ABDEHPFG'  # H = delayed D, P = delayed E. Z is the carry-in, never preloaded.
EMPTY = frozenset()

def advance(live):
    """Gather raw neighborhoods with the top left as the most significant bit."""
    boundary={(x+i,y+j) for x,y in live for i in (-1,0,1) for j in (-1,0,1)}
    out=set()
    for x,y in boundary:
        word=0
        for b in (y-1,y,y+1):
            for a in (x-1,x,x+1):
                word=(word<<1) | ((a,b) in live)
        if TABLE[word]:
            out.add((x,y))
    return frozenset(out)

SHAPES=[J0]
for _ in range(8):
    SHAPES.append(advance(SHAPES[-1]))
assert SHAPES[-1]==frozenset((x+2,y+1) for x,y in J0)

def j(t):
    m,r=divmod(t,8)
    return ((x+2*m,y+m) for x,y in SHAPES[r])

@lru_cache(8192)
def lane(k,t):
    if k=='A':return frozenset(j(t))
    if k=='B':return frozenset((x,10-y) for x,y in j(t))
    if k=='D':return frozenset((y+15,x-24) for x,y in j(t+1))
    if k=='E':return frozenset((x-12,y-4) for x,y in j(t+1))
    if k=='H':return frozenset((y+49,x-5) for x,y in j(t-182))
    if k=='P':return frozenset((x+22,y+15) for x,y in j(t-182))
    if k=='F':return frozenset((193-y,x-93) for x,y in j(t+2))
    if k=='G':return frozenset((x+12,87-y) for x,y in j(t+2))
    if k=='Z':return frozenset((x+34,29-y) for x,y in j(t-183))
    raise ValueError(k)

def shift(live,i,step=S):
    return frozenset((x+i*step[0],y+i*step[1]) for x,y in live)

def site(k,t,i):
    return shift(lane(k,t-i*T),i)

def halo(live):
    # Two live cells can share a radius-one window exactly at l-infinity distance <=2.
    return {(x+i,y+j) for x,y in live for i in range(-2,3) for j in range(-2,3)}

def dot(h,v):
    return h[0]*v[0]+h[1]*v[1]

velocity={}
offset={}
stride={}
for k in LANES+'Z':
    # Derive rather than assume the per-lane displacement.
    u,v=min(lane(k,0)),min(lane(k,8))
    d=(v[0]-u[0],v[1]-u[1])
    velocity[k]=d
    for t in range(8):
        assert advance(lane(k,t))==lane(k,t+1)
        assert shift(lane(k,t),1,d)==lane(k,t+8)
        assert site('Z',t,1)==lane('G',t)
    offset[k]={(8*x-t*d[0],8*y-t*d[1]) for t in range(8) for x,y in lane(k,t)}
    stride[k]=(8*S[0]-T*d[0],8*S[1]-T*d[1])
    assert stride[k][0]>0

def separation_bounds(k,l):
    """Maximum potentially interacting site difference and look-back in ticks.

    At time -u, difference (later cell minus earlier cell) scaled by 8 is
    i*stride[l] + u*(velocity[k]-velocity[l]) + offset[l]-offset[k].
    A contact requires each component in [-16,16]. Project normally to
    the time drift for a finite bound on i, then bound u on a moving axis.
    """
    d=tuple(a-b for a,b in zip(velocity[k],velocity[l]))
    h=(d[1],-d[0]) if any(d) else (1,0)
    coeff=abs(dot(h,stride[l]))
    assert dot(d,h)==0 and coeff>0
    def budget(h):
        a=[dot(h,p) for p in offset[k]]
        b=[dot(h,p) for p in offset[l]]
        return max(max(a)-min(b),max(b)-min(a))+16*sum(map(abs,h))
    last=budget(h)//coeff
    if not any(d):
        return last,8
    axis=max(range(2),key=lambda a:abs(d[a]))
    h2=(1,0) if axis==0 else (0,1)
    ticks=(budget(h2)+last*abs(stride[l][axis]))//abs(d[axis])
    return last,ticks

def approaches():
    upper_i=upper_ticks=checks=0
    for k,l in product(LANES,repeat=2):
        last,ticks=separation_bounds(k,l)
        upper_i=max(last,upper_i)
        upper_ticks=max(ticks,upper_ticks)
        for i in range(last+1):
            if i==0 and k==l:
                continue
            for t in range(-ticks,0):
                assert not halo(lane(k,t))&site(l,t,i),(k,l,i,t)
                checks+=1
    assert (checks,upper_i,upper_ticks)==(26634,1,1059)
    print("Incoming tests",checks,"max site difference",upper_i,"max look-back",upper_ticks)

def initial(word,t):
    return frozenset().union(*(lane(k,t) for k,v in zip('ABZDEHPFG',(*word,1,1,1,1,1,1)) if v))

def target(word,t):
    carry,unit=divmod(sum(word),2)
    return (lane('P',t) if unit else EMPTY)|(lane('G',t) if carry else EMPTY)

def induction():
    assert velocity['G']==velocity['Z']
    lo={k:min(p[0] for p in offset[k]) for k in LANES}
    hi={k:max(p[0] for p in offset[k]) for k in LANES}
    # All old sums occupy x-ordered strips, even after the final stage.
    assert hi['P']-lo['P']+16 < stride['P'][0]
    assert velocity['P'][0]==velocity['G'][0] and hi['P']+16<lo['G']
    cases={w:initial(w,0) for w in product((0,1),repeat=3)}
    counts=Counter()
    for t in range(T+1):
        if t>=468:
            for word,current in cases.items():
                assert current==target(word,t),(t,word)
        if t==T:break
        complete=EMPTY.union(*cases.values())
        near=halo(complete)
        a,b=8*min(x for x,y in complete),8*max(x for x,y in complete)
        latest_sum=hi['P']+velocity['P'][0]*t-stride['P'][0]
        # Every past sum is to the left of every future arrival.
        for k in LANES:
            f=lo[k]+velocity[k][0]*t
            assert latest_sum+16 < f+stride[k][0]
            # Every excluded future index has minimum x > active maximum + 2.
            last=(b+16-f)//stride[k][0]
            for i in range(1,last+1):
                assert not near&site(k,t,i),(t,k,i)
                counts['future']+=1
        last=(hi['P']+velocity['P'][0]*t+16-a)//stride['P'][0]
        for i in range(1,last+1):
            assert not near&site('P',t,-i),(t,'P',-i)
            counts['past']+=1
        cases={w:advance(s) for w,s in cases.items()}
    assert counts['past']==0 and counts['future']==10533
    print("Whole-state tests",len(cases)*T,"future",counts['future'],"past",counts['past'])

def stress(step,x=3,y=1):
    # Least significant first. The only incoming carry must come from site zero.
    live=initial((x%2,y%2,0),-29)|shift(initial((x//2,y//2,0),-29-T),1,step)
    for _ in range(29+T+468):
        live=advance(live)
    result=x+y
    expected=EMPTY
    if result&1:expected|=lane('P',468+T)
    if result&2:expected|=shift(lane('P',468),1,step)
    if result&4:expected|=shift(lane('G',468),1,step)
    return live==expected,len(live),len(live^expected)

if __name__=='__main__':
    approaches()
    induction()
    assert stress(S)[0]
    for wrong in [(143,-24),(142,-23)]:
        result=stress(wrong)
        print('Changed spacing',wrong,'3+1 exact, population, cell mismatch',result)
        assert not result[0]
    print('PASS independent width certificate')
