"""Exact search with isolated-cell survival forbidden. Standard Python, no network."""
import base64, collections, itertools, math, pathlib, sys
from functools import lru_cache
ROOT = pathlib.Path(__file__).resolve().parent
MAP = (ROOT/'julian.rle').read_text().split('MAP')[1].split()[0]
BASE = ''.join(format(byte,'08b') for byte in base64.b64decode(MAP+'=='))
J = ((0,0),(1,0),(2,0),(3,0),(2,1),(2,2),(0,3),(2,3),(1,4))
SEED = ((0,0),(0,2),(1,3))
PUFFER = {41,61,113,115,119,124,171,187,325}
OSC = {41,61,68,115,119,124,171,325,367}
NINE = {41,78,99,115,119,124,171,255,511}

def norm(s):
    a=min(x for x,y in s)
    b=min(y for x,y in s)
    return tuple(sorted((x-a,y-b) for x,y in s))

def transforms(s):
    for i,j in itertools.product([-1,1],repeat=2):
        yield tuple((i*x,j*y) for x,y in s)
        yield tuple((i*y,j*x) for x,y in s)

def rep(k):
    pts=[((8-p)%3-1,(8-p)//3-1) for p in range(9) if k>>p&1]
    return min(sum(1<<(4-x-3*y) for x,y in t) for t in transforms(pts))

REP = [rep(i) for i in range(512)]
assert len(set(REP))==102 and len(BASE)==512
assert all(BASE[k]==BASE[REP[k]] for k in range(512))

@lru_cache(4096)
def groups(s):
    # Scatter a source bit to the nine output neighborhoods which contain it.
    d={}
    for x,y in s:
        for bit,(i,j) in enumerate(OFFSETS):
            pos=x+i,y+j
            d[pos]=d.get(pos,0) | (1<<bit)
    bins=collections.defaultdict(list)
    for p,k in d.items():
        bins[REP[k]].append(p)
    return dict(bins)

OFFSETS=[(x,y) for y in (-1,0,1) for x in (-1,0,1)]
def step(s,on=()):
    return tuple(p for k,g in groups(s).items() if BASE[k]=='1' or k in on for p in g)

fixed={0}
phases=set()
s=J
for _ in range(8):
    phases.update(norm(q) for q in transforms(s))
    fixed.update(groups(s))
    s=step(s)
assert set(s)=={(x+2,y+1) for x,y in J} and len(phases)==64
assert {0,1,2}<=fixed and not any(int(BASE[k]) for k in (0,1,2,16)) and 16 not in fixed
free=set(REP)-fixed-{16}
assert len(free)==43 and all(BASE[k]=='0' for k in free)

def seeds():
    # Connected triples only. An isolated singleton is erased at tick one.
    shapes=set()
    for q in itertools.combinations(itertools.product(range(5),repeat=2),3):
        if min(x for x,y in q)==min(y for x,y in q)==0:
            shapes.add(min(norm(t) for t in transforms(q)))
    assert len(shapes)==88
    return sorted(q for q in shapes if all(any(a!=b and max(abs(a[0]-b[0]),abs(a[1]-b[1]))<=2
                                             for b in q) for a in q))

@lru_cache(None)
def count(n,left):
    return sum(math.comb(n,i) for i in range(min(n,left)+1))

def puffer_proof():
    def move(s):
        return {(x-7,y+7) for x,y in s}
    def gap(a,b):
        return min(max(abs(x-u),abs(y-v)) for x,y in a for u,v in b)
    history=[set(SEED)]
    for _ in range(124):
        history.append(set(step(tuple(history[-1]),PUFFER)))
    tile=history[124]-move(history[42])
    assert len(tile)==12 and set(step(tuple(tile),PUFFER))==tile
    assert all(norm(q) not in phases for q in history)
    assert history[124]==tile|move(history[42])
    assert gap(tile,move(tile))==4
    assert all(gap(tile,move(q))>2 for q in history[42:124])
    # Further copies are separated in x alone, even if y overlaps.
    assert max(x for q in history[42:124] for x,y in q)-14 < min(x for x,y in tile)-2
    assert all(len(q)+12>max(map(len,phases)) for q in history[42:124])
    print('Unbounded diagonal trail, tick 42 population',len(history[42]),'gain 12 every 82')

def census(seed,cap=43,horizon=None,guard=1800):
    stats=collections.Counter()
    examples=[]
    seen={}
    def visit(s,on,unread,t):
        left=cap-len(on)
        def finish(key):
            stats[key]+=count(len(unread),left)
        if len(s)<3:
            return finish('small')
        state=norm(s)
        if state in phases:
            examples.append((t,sorted(on),sorted(free-unread-on),count(len(unread),left)))
            return finish('target')
        if seed==SEED and on==PUFFER and not left:
            # The one completion is settled separately by finite induction.
            return finish('trail')
        if state in seen:
            period=t-seen[state]
            if period>=100:
                stats['maxperiod']=max(stats['maxperiod'],period)
            return finish('cycle')
        if horizon is not None and t>=horizon:
            return finish('horizon')
        if t>=guard or len(s)>256:
            return finish('unresolved')
        if t<5 and len({norm(q) for q in transforms(state)})<8:
            return finish('symmetric')
        seen[state]=t
        parts=groups(state)
        live=tuple(p for k,g in parts.items() if BASE[k]=='1' or k in on for p in g)
        choices=sorted(unread.intersection(parts))
        rest=unread.difference(choices)
        for i in range(min(left,len(choices))+1):
            for new in itertools.combinations(choices,i):
                nxt=live+tuple(p for k in new for p in parts[k])
                visit(nxt,on.union(new),rest,t+1)
        del seen[state]
    visit(seed,set(),free,0)
    assert sum(v for k,v in stats.items() if k!='maxperiod')==count(43,cap)
    return stats,sorted(examples)

def main():
    sys.setrecursionlimit(3000)
    puffer_proof()
    other=collections.Counter()
    ss=seeds()
    assert len(ss)==31
    for seed in ss:
        if seed!=SEED:
            stat,hits=census(seed)
            assert not hits and not stat['unresolved']
            other.update(stat)
    print('All other connected triples resolve for unrestricted time:',len(ss)-1,dict(other),flush=True)
    stats,hits=census(SEED,43,16)
    print('Through 16',dict(stats),flush=True)
    for hit in hits:
        print('entry, on, off, completions:',*hit,flush=True)
    assert not stats['unresolved'] and [x[0] for x in hits]==[16,16]
    assert stats['target']==2**25 and {len(h[1]) for h in hits}=={10,12}
    st,examples=census(SEED,9)
    print('At most 9 changes, all time',dict(st),examples,flush=True)
    assert not st['unresolved'] and st['target']==st['trail']==1 and st['maxperiod']==308
    assert len(examples)==1 and examples[0][:2]==(33,sorted(NINE))
    print('PASS')

if __name__=='__main__':
    main()
