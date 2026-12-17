"""Exact local single-flip recovery within four ticks across all orbit-compatible rules."""
from search import canonical
from itertools import product
import json
s=json.load(open('solution.json'))
live=set(s['live'])
c=[canonical(m) for m in range(512)]
seed={(x,y) for y,row in enumerate(s['seed']) for x,b in enumerate(row) if b=='J'}
def neighbors(a):
    d={}
    for x,y in a:
        for i in range(9):
            p=x+1-i%3,y+1-i//3
            d[p]=d.get(p,0)|(1<<i)
    return {p:c[m] for p,m in d.items()}
known={m for m in c if m.bit_count()<2}
frames=[seed]
for i in range(16):
    d=neighbors(frames[-1])
    known.update(d.values())
    frames.append({p for p,m in d.items() if m in live})
assert len(known)==59
def repair(a,t,end,on,off):
    if a==frames[t]:
        yield t,on-live,off-known
        return
    if t>=end or not a:return
    d=neighbors(a)
    if any(all(max(abs(x-i),abs(y-j))>end-t for i,j in a) for x,y in frames[end]):return
    if t==end-1:
        b=frames[end]
        if not b<=d.keys():return
        yes={d[p] for p in b}
        no={d[p] for p in d.keys()-b}
        if not (yes&off or no&on or yes&no):yield end,(on|yes)-live,(off|no)-known
        return
    free=list(set(d.values())-on-off)
    for bits in product([0,1],repeat=len(free)):
        yes=on|{m for m,b in zip(free,bits) if b}
        no=off|(set(free)-yes)
        yield from repair({p for p,m in d.items() if m in yes},t+1,end,yes,no)

def direct(t,p,rule):
    # Evolve a square bounding box independently of the sparse accumulator.
    a=frames[t]^{p}
    for step in range(1,5):
        if not a: return False
        xs,ys=zip(*a)
        a={(x,y) for x in range(min(xs)-1,max(xs)+2)
           for y in range(min(ys)-1,max(ys)+2)
           if c[sum(1<<i for i in range(9) if (x+i%3-1,y+i//3-1) in a)] in rule}
        if a==frames[t+step]:return True
    return False

if __name__=='__main__':
    events={}
    for t in range(8):
        for p in sorted(neighbors(frames[t])):
            events[t,p]=list(repair(frames[t]^{p},t,t+4,live,known-live))
    possible=[e for e in events.values() if e]
    assert len(events)==279 and len(possible)==17
    assert sum(bool(e) for (t,p),e in events.items() if p in frames[t])==1
    # An optimum always has a representative with only required positive bits enabled.
    options={frozenset()}
    for e in possible:
        options |= {a|yes for a in options for _,yes,no in e}
    def score(extra):
        return sum(any(yes<=extra and not no&extra for _,yes,no in e) for e in possible)
    best=max(map(score,options))
    winners=[a for a in options if score(a)==best]
    smallest=min(winners,key=lambda a:(len(a),sorted(a)))
    for extra in [set(),smallest,set(c)-known]:
        for (t,p),e in events.items():
            assert direct(t,p,live|extra)==any(yes<=extra and not no&extra for _,yes,no in e)
    print("Baseline",score(set()),"maximum",best,"smallest added classes",sorted(smallest))
