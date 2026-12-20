"""All six-live-cell starts that become the clean axial ship, up to D4 and translation."""
import csv
from collections import Counter
from kinetics import (D, ROOT, RULE, canonical, norm, offsets, shift, step, touching, transform)
from scatter import classify

def grow(smaller):
    out = set()
    for state in smaller:
        fringe = {(x+i,y+j) for x,y in state for i,j in D}
        for new in fringe.difference(state):
            out.add(canonical(state+(new,)))
    return out

def orientations(shapes):
    return {norm(transform(s,g)) for s in shapes for g in range(8)}

def possible(a,b):
    # Up to the first contact, these two independent histories are exact.
    # If the pair of states repeats untranslated, there are no new offsets.
    seen,shifts=set(),set()
    excluded = offsets(a,b)
    while a and b and (a,b) not in seen:
        assert len(seen)<256
        seen.add((a,b))
        a,b=step(a),step(b)
        shifts.update(offsets(a,b))
    return shifts-excluded

def joined(left,right):
    variants = orientations(right)
    out = set()
    for base in left:
        a = frozenset(base)
        for b in variants:
            for r in possible(a,b):
                q = shift(b,r)
                assert not touching(a,q)
                out.add(canonical(a|q))
    return out

def smaller(classes,pairpairs):
    # A site with no neighbor up to Chebyshev distance two can be deleted
    # without changing the first update. This reduces all singleton cases.
    assert all(RULE[k]==0 for k in range(512) if k.bit_count()<=1)
    extras = {4:pairpairs,5:joined(classes[3],classes[2])}
    for n in range(1,6):
        seeds=classes[n]|extras.get(n,set())
        names=[]
        for seed in sorted(seeds):
            _,free,rest,_=classify(frozenset(seed))
            if free:
                assert len(free)==1 and free[0][0]=='J' and not rest
                names.append(seed)
        assert len(names)==(2 if n==5 else 0)
        print('smaller',n,'tested',len(seeds),'moving',len(names),flush=True)

def census():
    classes = [set(),{((0,0),)}]
    for _ in range(2,7):
        classes.append(grow(classes[-1]))
    print('connected classes n=1..6',list(map(len,classes[1:])),flush=True)
    assert list(map(len,classes[1:5]))==[1,5,31,430]
    pairpairs=joined(classes[2],classes[2])
    smaller(classes,pairpairs)
    # In a 2+2+2 start some pair of components must first come within
    # range. Group these four original cells, even for simultaneous hits.
    # The third pair must later or simultaneously reach the four-cell
    # trajectory. Otherwise no component can produce translation.
    groups = {
        '6': classes[6],
        '4+2': joined(classes[4],classes[2]),
        '3+3': joined(classes[3],classes[3]),
        '2+2+2': joined(pairpairs,classes[2]),
    }
    assert sum(map(len,groups.values()))==len(set.union(*groups.values()))
    assert list(map(len,groups.values()))==[118157,19820,10275,1105]
    rows=[]
    for kind,seeds in groups.items():
        counts = Counter()
        slowest = 0
        for cells in sorted(seeds):
            try:
                i,free,rest,h=classify(frozenset(cells))
            except AssertionError:
                print('unclassified',kind,cells,flush=True)
                raise
            name=''.join(sorted(k for k,p in free))+('S' if rest else '') or 'empty'
            counts[name]+=1
            slowest=max(slowest,i)
            if free:
                rows.append((kind,name,i,' '.join(f'{x},{y}' for x,y in cells)))
        print(kind,len(seeds),sorted(counts.items()),'maximum diagnostic tick',slowest,flush=True)
    with (ROOT/'six_movers.csv').open('w',newline='') as f:
        out=csv.writer(f)
        out.writerow(['components','outcome','entry_or_split_tick','coordinates'])
        out.writerows(rows)
    axial=[v for v in rows if 'C' in v[1]]
    assert axial==[('6','C',1,'0,0 0,6 2,1 2,5 3,2 3,4')]
    assert Counter(v[1] for v in rows)==Counter(C=1,J=53,JS=1)
    print('Axial results',axial)
    print('PASS')

if __name__=='__main__':
    census()
