"""Second simulator, no symmetry reduction. Check eventual behavior by exact repeats."""
from collections import Counter
from itertools import combinations, product
import base64
import csv

from seeds import ROOT, MAP


bits = base64.b64decode(MAP+'==')
live = {k for k in range(512) if bits[k//8] & (128 >> (k%8))}
offsets = list(product(range(-1,2), repeat=2))


def tick(shape):
    cells = {(x+i,y+j) for x,y in shape for i,j in offsets}
    result = set()
    for x,y in cells:
        n = 0
        for j,i in offsets:
            n = 2*n+((x+i,y+j) in shape)
        if n in live:
            result.add((x,y))
    return result


def settle(seed):
    shape = set(seed)
    seen = {}
    for t in range(257):
        if not shape:
            return 'empty',t,0,0,0
        x = min(a for a,b in shape)
        y = min(b for a,b in shape)
        k = frozenset((a-x,b-y) for a,b in shape)
        if k in seen:
            start,x0,y0 = seen[k]
            return ('moves' if (x,y)!=(x0,y0) else 'fixed site'),t,t-start,x-x0,y-y0
        seen[k] = (t,x,y)
        shape = tick(shape)
    return 'unknown',256,0,0,0


def check():
    assert not ({0}|{1<<i for i in range(9)}) & live
    for i,j in product(range(-2,3),repeat=2):
        if not (i or j):
            continue
        initial = {(0,0),(i,j)}
        state = initial
        visited = set()
        while state and frozenset(state) not in visited:
            assert len(visited)<10
            assert all(min(0,i)-1<=x<=max(0,i)+1 and min(0,j)-1<=y<=max(0,j)+1 for x,y in state)
            visited.add(frozenset(state))
            state = tick(state)
    counts = Counter()
    latest = {}
    movers = []
    for n,side in [(1,1),(2,3),(3,5),(4,9),(5,5)]:
        grid = list(product(range(side),repeat=2))
        for head in range(side):
            for tail in combinations(grid[head+1:],n-1):
                seed = (grid[head],)+tail
                if head and all(y for x,y in tail):
                    continue
                if n==4 and any(all(a==b or max(abs(a[0]-b[0]),abs(a[1]-b[1]))>2
                                    for b in seed) for a in seed):
                    continue
                label,t,p,dx,dy = settle(seed)
                key = n,side,label,p
                counts[key] += 1
                latest[key] = max(latest.get(key,0),t)
                if label in ('moves','unknown'):
                    movers.append((seed,t,p,dx,dy))
    with (ROOT/'seed_check.csv').open('w',newline='') as f:
        w = csv.writer(f)
        w.writerow(['cells','box','outcome','period','translations_removed_count','latest_detection'])
        for key in sorted(counts):
            w.writerow([*key,counts[key],latest[key]])
    print('Totals',sum(counts.values()),'interesting',len(movers),movers[:10])
    seed = {(0,0),(0,1),(1,0),(1,2),(1,4)}
    for t in range(12):
        print(t,len(seed),sorted(seed))
        seed = tick(seed)


if __name__=='__main__':
    check()
