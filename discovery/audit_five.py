"""Replay all orientations with a second simulator, independently generating shapes."""
from itertools import product
from collections import Counter
import csv
from seeds import RULE, J, ROOT, step, variants, anchor


def connected(size):
    # Pin the lexicographically least point at (0,0). Grow in all orders.
    current = {frozenset([(0,0)])}
    for _ in range(size-1):
        current = {s|{(x+i,y+j)} for s in current for x,y in s
                   for i,j in product(range(-2,3),repeat=2)
                   if (x+i,y+j)>(0,0) and (x+i,y+j) not in s}
    return current


def paths(s):
    states=[s]
    for _ in range(9):
        states.append(step(states[-1]))
    assert states[7]==states[9]
    return states


def apart():
    triples=[paths(s) for s in connected(3)]
    for p in connected(2):
        pairs=paths(p)
        for triples_path in triples:
            # Compute possible translations using Minkowski differences and a
            # 2-cell expansion, then remove translations interacting initially.
            def close(a,b):
                return {(x-u+i,y-v+j) for x,y in a for u,v in b
                        for i,j in product(range(-2,3),repeat=2)}
            offsets=set()
            for t in range(1,9):
                offsets.update(close(pairs[t],triples_path[t]))
            for i,j in offsets-close(p,triples_path[0]):
                yield p|{(x+i,y+j) for x,y in triples_path[0]}


def audit():
    assert RULE[0]==0
    outputs={}
    for n in range(1,512):
        s={(k%3,k//3) for k in range(9) if n & 1<<(8-k)}
        assert (s and len(s)>1) or RULE[n]==0
        for swap,i,j in product(range(2),(-1,1),(-1,1)):
            code=sum(1<<(4-i*(p[swap]-1)-3*j*(p[1-swap]-1)) for p in s)
            assert RULE[n]==RULE[code]
    with (ROOT/'five_counts.csv').open() as f:
        expected=Counter({(r['type'],r['outcome'],int(r['period'])):int(r['translation_classes'])
                          for r in csv.DictReader(f)})
    totals=Counter()
    for label,space in [('connected',connected(5)),('two_plus_three',apart())]:
        for s in space:
            state=s
            seen={}
            while state:
                key,x,y=anchor(state)
                if key in seen:
                    t,i,j=seen[key]
                    kind='moves' if (i,j)!=(x,y) else 'fixed site'
                    totals[label,kind,len(seen)-t]+=1
                    if kind=='moves':
                        outputs[min(variants(s))]=t
                    break
                assert len(seen)<257
                seen[key]=len(seen),x,y
                state=step(state)
            else:
                totals[label,'empty',0]+=1
    assert totals==expected,(totals,expected)
    (small,t1),(large,t2)=sorted(outputs.items(),key=lambda item:item[1])
    assert (t1,t2)==(2,9)
    for seed,wait in [(large,13),(small,6)]:
        s=set(seed)
        for t in range(wait):
            if t==7:
                assert min(variants(s))==small
            s=step(s)
        assert min(variants(s))==min(variants(J))
    print('Verified all 512 masks and',sum(totals.values()),'five-cell placements.',outputs)


if __name__=='__main__':
    audit()
