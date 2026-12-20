"""Certified lower bounds on the number of rules admitting four-cell movers."""
import csv
from collections import Counter
from functools import lru_cache
from family_search import connected, walk, bits, RULE, evolve, anchor, variants, J, free, ROOT
from seeds import step
from test_light import independent_tick


@lru_cache(None)
def union(cubes):
    """Count satisfying 32-bit strings by splitting on one constrained bit."""
    if not cubes:
        return 0
    if (0,0) in cubes:
        return 1<<32
    b=1<<max(range(32),key=lambda i:sum((mask>>i)&1 for mask,_ in cubes))
    return sum(union(frozenset((m&~b,a&~b) for m,a in cubes if not m&b or a&b==v))
               for v in (0,b))//2


def inclusion(cubes):
    terms=Counter()
    for m,a in sorted(cubes):
        for (n,b),count in list(terms.items()):
            if count and not ((a^b)&m&n):
                terms[m|n,a|b]-=count
        terms[m,a]+=1
    return sum(n*(1<<(32-m.bit_count())) for (m,a),n in terms.items())


def survey():
    phases=set()
    s=J
    for _ in range(8):
        phases.update(variants(s))
        s=step(s)
    all_moves=set()
    routes=set()
    counts=Counter()
    rows=[]
    assert not any(RULE[k] and bits[k] for k in range(512))
    for start in sorted(connected(4)):
        for kind,m,a,p,x,y in walk(start,0,0,{},limit=5):
            counts[kind]+=1
            if kind!='move':
                continue
            # Replay opposite settings of all unqueried outputs, one in each simulator.
            off={k for k in range(512) if RULE[k] or bits[k]&a}
            on=off|{k for k in range(512) if bits[k] and not bits[k]&m}
            s=set(start)
            seen={}
            entry=None
            for t in range(51):
                key,i,j=anchor(s)
                if key in phases and entry is None:
                    entry=t
                if key in seen:
                    t0,i0,j0=seen[key]
                    assert (t-t0,i-i0,j-j0)==(p,x,y)
                    break
                seen[key]=(t,i,j)
                nxt=evolve(s,off)
                assert independent_tick(s,on)==nxt
                s=nxt
            else:
                raise AssertionError('missing return')
            all_moves.add((m,a))
            if entry is not None:
                routes.add((m,a))
            labels=lambda v:' '.join(f'{"BS"[side]}{n}{c}' for k,(side,n,c) in enumerate(free) if v>>k&1)
            rows.append([start,p,x,y,entry,m,a,labels(a),labels(m^a)])
    assert union(frozenset([(45,1),(33685504,131072)]))==1275068416
    print(counts)
    for label,cubes in [('J',routes),('any moving orbit',all_moves)]:
        total=union(frozenset(cubes))
        assert total==inclusion(cubes)
        print(label,len(cubes),total)
    print('J paths',sum(row[4] is not None for row in rows))
    with (ROOT/'more_paths.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['start','period','dx','dy','J_entry','mask','enabled','on','off'])
        w.writerows(rows)


if __name__=='__main__':
    survey()
