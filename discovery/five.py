"""Global five-cell census via connected components. Uses integer lattice points."""
from itertools import product
from collections import Counter
import csv
from seeds import ROOT, anchor, variants
from verify_seed import settle, tick


def components():
    c = {1:{((0,0),)}}
    for n in range(2,6):
        c[n] = set()
        for s in c[n-1]:
            neighbors = {(x+i,y+j) for x,y in s for i,j in product(range(-2,3),repeat=2)}
            for p in neighbors.difference(s):
                c[n].add(anchor(s+(p,))[0])
        print(n,len(c[n]),'connected',flush=True)
    return c


def combine(c):
    # Distinct components cannot affect each other until one neighborhood
    # contains cells from both. Align each 2+3 pair at every possible first
    # interaction. Until then, separate evolutions give the exact states.
    paths = {}
    for seed in c[2]|c[3]:
        kind,t,p,_,_ = settle(seed)
        assert kind=='empty' or (kind=='fixed site' and p in (1,2))
        assert t<=7
        states = [set(seed)]
        for _ in range(8):
            states.append(tick(states[-1]))
        paths[seed] = states
    joined = set()
    for a,b in product(c[2],c[3]):
        forbidden = {(x-u+i,y-v+j) for x,y in a for u,v in b
                     for i,j in product(range(-2,3),repeat=2)}
        # By t=7 both histories are empty or on cycles of period dividing 2.
        for left,right in zip(paths[a][1:],paths[b][1:]):
            if not left or not right:
                break
            for x,y in left:
                for u,v in right:
                    for i,j in product(range(-2,3),repeat=2):
                        offset = x-u+i,y-v+j
                        if offset not in forbidden:
                            forbidden.add(offset)
                            joined.add(anchor(a+tuple((xx+offset[0],yy+offset[1]) for xx,yy in b))[0])
    return joined


def census():
    c = components()
    separate = combine(c)
    assert not separate & c[5]
    print('disconnected with potential interaction',len(separate),flush=True)
    records = Counter()
    with (ROOT/'five_movers.csv').open('w',newline='') as file:
        out = csv.writer(file)
        out.writerow(['type','detection','period','dx','dy','seed','copies'])
        for category,seeds in [('connected',c[5]),('two_plus_three',separate)]:
            pending = set(seeds)
            while pending:
                seed = pending.pop()
                orbit = set(variants(seed))
                assert orbit <= seeds
                pending.difference_update(orbit)
                kind,t,p,dx,dy = settle(seed)
                records[category,kind,p]+=len(orbit)
                if kind in ('moves','unknown'):
                    out.writerow([category,t,p,dx,dy,seed,len(orbit)])
    with (ROOT/'five_counts.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['type','outcome','period','translation_classes'])
        for key in sorted(records):
            w.writerow([*key,records[key]])
    print(records)


if __name__=='__main__':
    census()
